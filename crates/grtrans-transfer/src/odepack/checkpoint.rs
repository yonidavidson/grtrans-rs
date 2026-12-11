//! The COMMON-block portion of an original ODEPACK checkpoint. Native drivers
//! also require their real/integer work arrays and the caller's integration
//! variables to resume. A running Rust solver keeps its history in an owned
//! session and can be checkpointed in memory by cloning that session.
use super::SolverError;

/// Real and integer arrays in one named Fortran COMMON block.
#[derive(Clone, Debug, PartialEq)]
pub struct CommonBlock<const R: usize, const I: usize> {
    pub real: [f64; R],
    pub integer: [i32; I],
}

impl<const R: usize, const I: usize> Default for CommonBlock<R, I> {
    fn default() -> Self {
        Self {
            real: [0.; R],
            integer: [0; I],
        }
    }
}

/// The six COMMON blocks used by the save/restore entry points in opkda1.f.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CommonBlocks {
    pub dls001: CommonBlock<218, 37>,
    pub dlss01: CommonBlock<6, 34>,
    pub dlsa01: CommonBlock<22, 9>,
    pub dlsr01: CommonBlock<5, 9>,
    pub dlpk01: CommonBlock<4, 13>,
    pub dls002: CommonBlock<1, 4>,
}

#[derive(Clone, Copy, Debug)]
pub enum CommonLayout {
    /// DLSODE, DLSODI and DLSOIBT.
    Dsrcom,
    /// DLSODES and DLSODIS.
    Dsrcms,
    /// DLSODA.
    Dsrcma,
    /// DLSODAR.
    Dsrcar,
    /// DLSODPK.
    Dsrcpk,
    /// DLSODKR. Its native packed layout overlaps the last two DLS002 integers
    /// with the first two root-search integers. Clone a Rust session to preserve both.
    Dsrckr,
}

#[derive(Clone, Copy)]
enum Block {
    Core,
    Sparse,
    AdamsBdf,
    Roots,
    Krylov,
    Switching,
}
impl CommonLayout {
    // Native starts in RSAV and ISAV, zero based. DSRCKR writes the root
    // block over the last two DLS002 integers in the pinned Fortran source.
    fn blocks(self) -> &'static [(Block, usize, usize)] {
        use Block::*;
        match self {
            Self::Dsrcom => &[(Core, 0, 0)],
            Self::Dsrcms => &[(Core, 0, 0), (Sparse, 218, 37)],
            Self::Dsrcma => &[(Core, 0, 0), (AdamsBdf, 218, 37)],
            Self::Dsrcar => &[(Core, 0, 0), (AdamsBdf, 218, 37), (Roots, 240, 46)],
            Self::Dsrcpk => &[(Core, 0, 0), (Krylov, 218, 37)],
            Self::Dsrckr => &[
                (Core, 0, 0),
                (Switching, 218, 37),
                (Roots, 219, 39),
                (Krylov, 224, 48),
            ],
        }
    }
    /// Numbers of real RSAV words and integer ISAV words, respectively.
    pub fn lengths(self) -> (usize, usize) {
        match self {
            Self::Dsrcom => (218, 37),
            Self::Dsrcms => (224, 71),
            Self::Dsrcma => (240, 46),
            Self::Dsrcar => (245, 55),
            Self::Dsrcpk => (222, 50),
            Self::Dsrckr => (228, 63),
        }
    }
    fn check(self, nr: usize, ni: usize) -> Result<(), SolverError> {
        let (r, i) = self.lengths();
        if nr < r || ni < i {
            return Err(SolverError::InsufficientWorkspace);
        }
        Ok(())
    }
    /// JOB=1. Write only the RSAV and ISAV prefix used by this driver.
    pub fn save(
        self,
        state: &CommonBlocks,
        rsav: &mut [f64],
        isav: &mut [i32],
    ) -> Result<(), SolverError> {
        self.check(rsav.len(), isav.len())?;
        for &(block, rs, is) in self.blocks() {
            let (r, i): (&[f64], &[i32]) = match block {
                Block::Core => (&state.dls001.real, &state.dls001.integer),
                Block::Sparse => (&state.dlss01.real, &state.dlss01.integer),
                Block::AdamsBdf => (&state.dlsa01.real, &state.dlsa01.integer),
                Block::Roots => (&state.dlsr01.real, &state.dlsr01.integer),
                Block::Krylov => (&state.dlpk01.real, &state.dlpk01.integer),
                Block::Switching => (&state.dls002.real, &state.dls002.integer),
            };
            rsav[rs..rs + r.len()].copy_from_slice(r);
            isav[is..is + i.len()].copy_from_slice(i);
        }
        Ok(())
    }
    /// JOB=2. Restore only the COMMON blocks used by this driver. Short input
    /// arrays are rejected before modifying any block.
    pub fn restore(
        self,
        state: &mut CommonBlocks,
        rsav: &[f64],
        isav: &[i32],
    ) -> Result<(), SolverError> {
        self.check(rsav.len(), isav.len())?;
        for &(block, rs, is) in self.blocks() {
            let (r, i): (&mut [f64], &mut [i32]) = match block {
                Block::Core => (&mut state.dls001.real, &mut state.dls001.integer),
                Block::Sparse => (&mut state.dlss01.real, &mut state.dlss01.integer),
                Block::AdamsBdf => (&mut state.dlsa01.real, &mut state.dlsa01.integer),
                Block::Roots => (&mut state.dlsr01.real, &mut state.dlsr01.integer),
                Block::Krylov => (&mut state.dlpk01.real, &mut state.dlpk01.integer),
                Block::Switching => (&mut state.dls002.real, &mut state.dls002.integer),
            };
            r.copy_from_slice(&rsav[rs..rs + r.len()]);
            i.copy_from_slice(&isav[is..is + i.len()]);
        }
        Ok(())
    }
}
