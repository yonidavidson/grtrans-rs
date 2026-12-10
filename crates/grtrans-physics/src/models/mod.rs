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
