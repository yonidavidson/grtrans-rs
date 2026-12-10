//! Standalone camera storage and the two native `write_raytrace_camera` formats.
use crate::{fits, inputs::Inputs, run::Image};
use std::io::{self, Write};

fn invalid(reason: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, reason)
}

impl Image {
    /// Allocate a camera with diagnostics after the Stokes channels. Rust
    /// initializes the positions of unsaved pixels to zero.
    pub fn camera(nx: usize, ny: usize, nvals: usize, nextra: usize, nu: f64) -> io::Result<Self> {
        let nvals = nvals
            .checked_add(nextra)
            .ok_or_else(|| invalid("camera channel count overflow"))?;
        let pixels = nx
            .checked_mul(ny)
            .ok_or_else(|| invalid("camera pixel count overflow"))?;
        let count = pixels
            .checked_mul(nvals)
            .ok_or_else(|| invalid("camera sample count overflow"))?;
        let mut ab = Vec::new();
        let mut ivals = Vec::new();
        ab.try_reserve_exact(pixels).map_err(io::Error::other)?;
        ivals.try_reserve_exact(count).map_err(io::Error::other)?;
        ab.resize(pixels, [0.; 2]);
        ivals.resize(count, 0.);
        Ok(Self {
            nx,
            ny,
            nvals,
            nu,
            ab,
            ivals,
        })
    }

    /// Store a position and all output channels for one zero-based pixel.
    /// Saving a pixel again replaces its previous position and values.
    pub fn save_pixel(
        &mut self,
        index: usize,
        position: [f32; 2],
        values: &[f32],
    ) -> io::Result<()> {
        if values.len() != self.nvals {
            return Err(invalid("wrong number of camera channels"));
        }
        let start = index
            .checked_mul(self.nvals)
            .ok_or_else(|| invalid("invalid pixel index"))?;
        let end = start
            .checked_add(self.nvals)
            .ok_or_else(|| invalid("invalid pixel index"))?;
        let slot = self
            .ab
            .get_mut(index)
            .ok_or_else(|| invalid("invalid pixel index"))?;
        let data = self
            .ivals
            .get_mut(start..end)
            .ok_or_else(|| invalid("invalid camera storage"))?;
        *slot = position;
        data.copy_from_slice(values);
        Ok(())
    }

    /// Release both pixel arrays and retain the dimensions, as in
    /// `del_raytrace_camera`. Dropping the whole image also releases storage.
    pub fn release_pixels(&mut self) {
        self.ab = Vec::new();
        self.ivals = Vec::new();
    }

    pub(crate) fn validate_storage(&self) -> io::Result<()> {
        if self.nx.checked_mul(self.ny) != Some(self.ab.len())
            || self.ab.len().checked_mul(self.nvals) != Some(self.ivals.len())
        {
            return Err(invalid("camera dimensions do not match its pixel arrays"));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy)]
pub enum CameraFormat {
    Binary,
    Fits,
}

/// Native per-frame keyword. Binary records contain its single-precision
/// value. FITS stores the name, value and comment on the image extension.
#[derive(Debug, Clone, Copy)]
pub struct CameraKeyword<'a> {
    pub name: &'a str,
    pub value: f32,
    pub comment: &'a str,
}

pub(crate) fn standard_keywords(image: &Image) -> [CameraKeyword<'static>; 3] {
    [
        CameraKeyword {
            name: "NX",
            value: image.nx as f32,
            comment: "# x pixels",
        },
        CameraKeyword {
            name: "NY",
            value: image.ny as f32,
            comment: "# y pixels",
        },
        CameraKeyword {
            name: "NU",
            value: image.nu as f32,
            comment: "Frequency (Hz)",
        },
    ]
}

/// Write a standalone frame to a stream positioned at the start or end of a
/// camera file. Set `first` for the initial frame, which supplies the FITS
/// primary pixel positions. Binary frames always include their own positions.
pub fn write_raytrace_camera(
    output: &mut impl Write,
    image: &Image,
    format: CameraFormat,
    first: bool,
    keys: &[CameraKeyword<'_>],
) -> io::Result<()> {
    image.validate_storage()?;
    match format {
        CameraFormat::Binary => write_binary_frame(output, image, keys),
        CameraFormat::Fits => fits::write_standalone_frame(output, image, first, keys, None),
    }
}

/// Write a frame with the native GRTRANS input metadata in its FITS header.
pub fn kwrite_raytrace_camera(
    output: &mut impl Write,
    image: &Image,
    first: bool,
    keys: &[CameraKeyword<'_>],
    inputs: &Inputs,
) -> io::Result<()> {
    if inputs.cflag == 1 {
        image.validate_storage()?;
        fits::write_standalone_frame(output, image, first, keys, Some(inputs))
    } else {
        write_raytrace_camera(output, image, CameraFormat::Binary, first, keys)
    }
}

/// Native sequential records use signed four-byte lengths and default REALs.
fn write_binary_frame(
    output: &mut impl Write,
    image: &Image,
    keys: &[CameraKeyword<'_>],
) -> io::Result<()> {
    let word = |value: usize| {
        i32::try_from(value).map_err(|_| invalid("camera value exceeds a four-byte integer"))
    };
    let dimensions = [word(image.nx)?, word(image.ny)?, word(image.nvals)?];
    let key_count = word(keys.len())?;
    let loc_bytes = word(std::mem::size_of_val(image.ab.as_slice()))?;
    let val_bytes = word(std::mem::size_of_val(image.ivals.as_slice()))?;
    fn record<W: Write>(
        output: &mut W,
        size: i32,
        body: impl FnOnce(&mut W) -> io::Result<()>,
    ) -> io::Result<()> {
        output.write_all(&size.to_le_bytes())?;
        body(output)?;
        output.write_all(&size.to_le_bytes())
    }
    record(output, 12, |w| {
        for d in dimensions {
            w.write_all(&d.to_le_bytes())?;
        }
        Ok(())
    })?;
    record(output, 4, |w| w.write_all(&key_count.to_le_bytes()))?;
    for key in keys {
        record(output, 4, |w| w.write_all(&key.value.to_le_bytes()))?;
    }
    record(output, loc_bytes, |w| {
        for &p in image.ab.iter().flatten() {
            w.write_all(&p.to_le_bytes())?;
        }
        Ok(())
    })?;
    record(output, val_bytes, |w| {
        for &v in &image.ivals {
            w.write_all(&v.to_le_bytes())?;
        }
        Ok(())
    })
}
