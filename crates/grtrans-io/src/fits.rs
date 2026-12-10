//! Typed access to the CFITSIO image operations in upstream `fits.f90`.
//! HDUs, random groups and pixel offsets are one-based. Images are linear
//! slices in FITS order, with the first axis varying fastest.
use fitsio_sys as sys;
use std::ffi::{CStr, CString};
use std::fmt;
use std::path::Path;
use std::ptr::{self, NonNull};

#[derive(Debug)]
pub enum Error {
    Library(i32),
    InvalidArgument(&'static str),
}
impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidArgument(reason) => f.write_str(reason),
            Self::Library(code) => {
                let mut text = [0; sys::FLEN_STATUS as usize];
                // CFITSIO writes a null-terminated status string of at most FLEN_STATUS bytes.
                unsafe {
                    sys::ffgerr(*code, text.as_mut_ptr());
                }
                let message = unsafe { CStr::from_ptr(text.as_ptr()) }.to_string_lossy();
                write!(f, "CFITSIO error {code}: {message}")
            }
        }
    }
}
impl std::error::Error for Error {}
type Result<T> = std::result::Result<T, Error>;

fn checked(call: impl FnOnce(&mut i32) -> i32) -> Result<()> {
    let mut status = 0;
    call(&mut status);
    if status == 0 {
        Ok(())
    } else {
        Err(Error::Library(status))
    }
}
fn cstring(bytes: &[u8]) -> Result<CString> {
    CString::new(bytes)
        .map_err(|_| Error::InvalidArgument("FITS argument contains an interior NUL"))
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ImageHeader {
    pub simple: bool,
    pub bitpix: i32,
    pub axes: Vec<i64>,
    pub parameter_count: i64,
    pub group_count: i64,
    pub extend: bool,
}

pub enum Keyword<'a> {
    Integer(i32),
    Float(f32, i32),
    Double(f64, i32),
    Text(&'a str),
}

/// Owns one CFITSIO handle. Call `close` to observe flush or close errors.
pub struct FitsFile {
    // Taking the pointer during close/delete ensures Drop cannot close it again.
    handle: Option<NonNull<sys::fitsfile>>,
}

macro_rules! pixel_io {
    ($read:ident,$write:ident,$ty:ty,$cfread:ident,$cfwrite:ident) => {
        /// Read consecutive pixels, optionally replacing undefined values with
        /// `null`. A zero replacement disables CFITSIO null checking.
        /// Returns true if an undefined value was replaced.
        pub fn $read(
            &mut self,
            group: i32,
            first: i64,
            null: $ty,
            pixels: &mut [$ty],
        ) -> Result<bool> {
            let len = i64::try_from(pixels.len())
                .map_err(|_| Error::InvalidArgument("pixel count exceeds i64"))?;
            let mut any = 0;
            checked(|s| unsafe {
                sys::$cfread(
                    self.raw(),
                    group.into(),
                    first,
                    len,
                    null,
                    pixels.as_mut_ptr(),
                    &mut any,
                    s,
                )
            })?;
            Ok(any != 0)
        }
        /// Write consecutive pixels starting at the one-based offset.
        pub fn $write(&mut self, group: i32, first: i64, pixels: &[$ty]) -> Result<()> {
            let len = i64::try_from(pixels.len())
                .map_err(|_| Error::InvalidArgument("pixel count exceeds i64"))?;
            // The CFITSIO write routines take a non-const pointer but only read the array.
            checked(|s| unsafe {
                sys::$cfwrite(
                    self.raw(),
                    group.into(),
                    first,
                    len,
                    pixels.as_ptr().cast_mut(),
                    s,
                )
            })
        }
    };
}
impl FitsFile {
    fn raw(&self) -> *mut sys::fitsfile {
        self.handle.expect("live CFITSIO handle").as_ptr()
    }
    fn acquire(open: impl FnOnce(*mut *mut sys::fitsfile, &mut i32) -> i32) -> Result<Self> {
        let mut raw = ptr::null_mut();
        checked(|s| open(&mut raw, s))?;
        let handle =
            NonNull::new(raw).ok_or(Error::InvalidArgument("CFITSIO returned an empty handle"))?;
        Ok(Self {
            handle: Some(handle),
        })
    }
    pub fn create(path: impl AsRef<Path>) -> Result<Self> {
        let name = cstring(path.as_ref().as_os_str().as_encoded_bytes())?;
        Self::acquire(|p, s| unsafe { sys::ffinit(p, name.as_ptr(), s) })
    }
    pub fn open(path: impl AsRef<Path>, read_write: bool) -> Result<Self> {
        let name = cstring(path.as_ref().as_os_str().as_encoded_bytes())?;
        Self::acquire(|p, s| unsafe { sys::ffopen(p, name.as_ptr(), read_write.into(), s) })
    }
    pub fn close(mut self) -> Result<()> {
        let p = self.handle.take().unwrap();
        checked(|s| unsafe { sys::ffclos(p.as_ptr(), s) })
    }
    pub fn delete(mut self) -> Result<()> {
        let p = self.handle.take().unwrap();
        checked(|s| unsafe { sys::ffdelt(p.as_ptr(), s) })
    }
    pub fn new_extension(&mut self) -> Result<()> {
        checked(|s| unsafe { sys::ffcrhd(self.raw(), s) })
    }
    pub fn select_hdu(&mut self, number: i32) -> Result<()> {
        let mut kind = 0;
        checked(|s| unsafe { sys::ffmahd(self.raw(), number, &mut kind, s) })
    }
    /// FTPHPS writes the standard header for an ordinary image.
    pub fn write_image_header(&mut self, bitpix: i32, axes: &[i64]) -> Result<()> {
        let count = axis_count(axes)?;
        let mut axes = axes.to_vec();
        checked(|s| unsafe { sys::ffphpsll(self.raw(), bitpix, count, axes.as_mut_ptr(), s) })
    }
    /// FTPHPR also accepts the random-group and extension parameters.
    pub fn write_header(&mut self, h: &ImageHeader) -> Result<()> {
        let count = axis_count(&h.axes)?;
        let mut axes = h.axes.clone();
        checked(|s| unsafe {
            sys::ffphprll(
                self.raw(),
                h.simple.into(),
                h.bitpix,
                count,
                axes.as_mut_ptr(),
                h.parameter_count,
                h.group_count,
                h.extend.into(),
                s,
            )
        })
    }
    // CFITSIO uses C long for the two output counts, including on 32-bit hosts.
    #[allow(clippy::unnecessary_cast)]
    pub fn header(&mut self) -> Result<ImageHeader> {
        // The FITS standard limits NAXIS to 999.
        let mut axes = [0; 999];
        let (mut simple, mut bitpix, mut count, mut params, mut groups, mut extend) =
            (0, 0, 0, 0, 0, 0);
        checked(|s| unsafe {
            sys::ffghprll(
                self.raw(),
                999,
                &mut simple,
                &mut bitpix,
                &mut count,
                axes.as_mut_ptr(),
                &mut params,
                &mut groups,
                &mut extend,
                s,
            )
        })?;
        let axes = axes
            .get(..count as usize)
            .ok_or(Error::InvalidArgument("invalid NAXIS in image header"))?
            .to_vec();
        Ok(ImageHeader {
            simple: simple != 0,
            bitpix,
            axes,
            parameter_count: params as i64,
            group_count: groups as i64,
            extend: extend != 0,
        })
    }
    pub fn write_keyword(&mut self, name: &str, value: Keyword<'_>, comment: &str) -> Result<()> {
        let name = cstring(name.as_bytes())?;
        let comment = cstring(comment.as_bytes())?;
        let n = name.as_ptr();
        let c = comment.as_ptr();
        let p = self.raw();
        match value {
            Keyword::Integer(x) => checked(|s| unsafe { sys::ffpkyj(p, n, x.into(), c, s) }),
            Keyword::Float(x, d) => checked(|s| unsafe { sys::ffpkye(p, n, x, d, c, s) }),
            Keyword::Double(x, d) => checked(|s| unsafe { sys::ffpkyd(p, n, x, d, c, s) }),
            Keyword::Text(x) => {
                let x = cstring(x.as_bytes())?;
                checked(|s| unsafe { sys::ffpkys(p, n, x.as_ptr(), c, s) })
            }
        }
    }
    pixel_io!(read_i32, write_i32, i32, ffgpvk, ffpprk);
    pixel_io!(read_f32, write_f32, f32, ffgpve, ffppre);
    pixel_io!(read_f64, write_f64, f64, ffgpvd, ffpprd);
}
fn axis_count(axes: &[i64]) -> Result<i32> {
    if axes.len() > 999 || axes.iter().any(|x| *x < 0) {
        return Err(Error::InvalidArgument("invalid image dimensions"));
    }
    Ok(axes.len() as i32)
}
impl Drop for FitsFile {
    fn drop(&mut self) {
        if let Some(p) = self.handle.take() {
            let _ = checked(|s| unsafe { sys::ffclos(p.as_ptr(), s) });
        }
    }
}
