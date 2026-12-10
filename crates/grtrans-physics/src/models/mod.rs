//! Fluid models (translations of `fluid_model_*.f90`).

pub mod ffjet;
pub mod harm;
pub mod harm3d;
pub mod harmpi;
pub mod hotspot;
pub mod iharm;
pub mod koral;
pub mod mb09;
pub mod numdisk;
pub mod phatdisk;
pub mod powerlaw;
pub mod sariaf;
pub mod schnittman;
pub mod sphacc;
pub mod thickdisk;
pub mod thindisk;
pub mod toy;

mod harm_grid;
mod mckinney_grid;
mod records;
mod snapshot_window;

/// Byte order used by the Fortran runtime to write a simulation grid.
#[derive(Clone, Copy, Debug)]
pub enum ByteOrder {
    Little,
    Big,
}

impl ByteOrder {
    fn float32(self, bytes: [u8; 4]) -> f32 {
        match self {
            Self::Little => f32::from_le_bytes(bytes),
            Self::Big => f32::from_be_bytes(bytes),
        }
    }
}
