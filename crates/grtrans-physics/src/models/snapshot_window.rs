//! Observer-time stepping and past-light-cone selection shared by HARM readers.
use grtrans_core::{four_vector::FourVector, kerr::bl2ks_time};
use std::sync::Arc;

pub(super) trait TimedSnapshot {
    const MODEL: &'static str;
    const DEFAULT_STEP: f32 = 20.0;
    /// Precision of the Fortran model's fractional observer-time offset (toffset).
    const DOUBLE_TIME_OFFSET: bool = false;
    fn time(&self) -> Option<f64>;
    fn same_grid(&self, other: &Self) -> bool;
}

#[derive(Clone, Debug)]
pub(super) struct SnapshotWindow<T> {
    frames: Vec<Arc<T>>,
    index: i32,
    step: f32,
    offset: f64,
}

impl<T: TimedSnapshot> SnapshotWindow<T> {
    pub(super) fn load(
        index: i32,
        count: i32,
        read: impl Fn(i32) -> Result<T, String>,
    ) -> Result<Self, String> {
        if count < 1 || index < count - 1 {
            return Err(format!(
                "{} requires a positive fnt and nonnegative snapshot indices",
                T::MODEL
            ));
        }
        let mut frames: Vec<Arc<T>> = Vec::new();
        for k in 0..count {
            let frame = read(index - k)?;
            if let Some(first) = frames.first() {
                Self::check_grid(first, &frame, index - k)?;
            }
            frames.push(Arc::new(frame));
        }
        let step = Self::spacing(&frames, T::DEFAULT_STEP, frames.len())?;
        Ok(Self {
            frames,
            index,
            step,
            offset: 0.0,
        })
    }

    fn check_grid(first: &T, next: &T, index: i32) -> Result<(), String> {
        if first.same_grid(next) {
            Ok(())
        } else {
            Err(format!(
                "incompatible {} snapshot grid at index {index}",
                T::MODEL
            ))
        }
    }

    fn spacing(frames: &[Arc<T>], previous: f32, new_count: usize) -> Result<f32, String> {
        let mut step = previous;
        for (i, pair) in frames.windows(2).enumerate() {
            let gap = pair[0]
                .time()
                .zip(pair[1].time())
                .map(|(new, old)| (new - old) as f32);
            let gap = gap.filter(|v| v.is_finite() && *v > 0.0).ok_or_else(|| {
                format!(
                    "{} dump times must be finite and increase with snapshot index",
                    T::MODEL
                )
            })?;
            // Upstream recomputes tstep only after reading at least two new snapshots.
            if i == 0 && new_count > 1 {
                step = gap;
            }
        }
        Ok(step)
    }

    pub(super) fn advance(
        &mut self,
        dt: f64,
        read: impl Fn(i32) -> Result<T, String>,
    ) -> Result<(), String> {
        if !dt.is_finite() || dt < 0.0 {
            return Err(format!("{} dt must be finite and nonnegative", T::MODEL));
        }
        let whole = (dt / f64::from(self.step)).floor();
        let offset = self.offset + dt - whole * f64::from(self.step);
        let (carry, remainder) = if T::DOUBLE_TIME_OFFSET {
            let step = f64::from(self.step);
            let carry = (offset / step).floor();
            (carry, offset - carry * step)
        } else {
            let offset = offset as f32;
            let carry = (offset / self.step).floor();
            (f64::from(carry), f64::from(offset - carry * self.step))
        };
        let shift = whole + carry;
        if !shift.is_finite() || shift > f64::from(i32::MAX - self.index) {
            return Err(format!("{} snapshot index overflows", T::MODEL));
        }
        let shift = shift as i32;
        if shift > 0 {
            let index = self.index + shift;
            let new_count = (shift as usize).min(self.frames.len());
            let mut frames = Vec::with_capacity(self.frames.len());
            for i in 0..new_count {
                let next = read(index - i as i32)?;
                Self::check_grid(self.newest(), &next, index - i as i32)?;
                frames.push(Arc::new(next));
            }
            frames.extend_from_slice(&self.frames[..self.frames.len() - new_count]);
            let step = Self::spacing(&frames, self.step, new_count)?;
            // Commit only after every new frame and its metadata have been checked.
            self.frames = frames;
            self.index = index;
            self.step = step;
        }
        self.offset = remainder;
        Ok(())
    }

    pub(super) fn newest(&self) -> &T {
        &self.frames[0]
    }

    pub(super) fn reference_time(&self, ray: &[FourVector], a: f32) -> Option<f64> {
        if self.frames.len() == 1 {
            return None;
        }
        ray.first()
            .map(|p| bl2ks_time(f64::from(p.data[1] as f32), 0.0, f64::from(a)))
    }

    pub(super) fn for_point(&self, point: &FourVector, a: f32, start: f64, epsilon: f64) -> &T {
        let time = bl2ks_time(
            f64::from(point.data[1] as f32),
            f64::from(point.data[0] as f32),
            f64::from(a),
        );
        let elapsed = (time - start) as f32;
        let delay = (epsilon - f64::from(elapsed)) as f32;
        let index = (delay / self.step).floor() as usize;
        &self.frames[index.min(self.frames.len() - 1)]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_failed_roll_can_be_retried_from_the_same_observer_time() {
        #[derive(Debug)]
        struct Frame(i32);
        impl TimedSnapshot for Frame {
            const MODEL: &'static str = "test";
            fn time(&self) -> Option<f64> {
                Some(f64::from(self.0) * 20.0)
            }
            fn same_grid(&self, _other: &Self) -> bool {
                true
            }
        }
        let read = |i| Ok(Frame(i));
        let mut window = SnapshotWindow::load(40, 3, read).unwrap();
        window.advance(10.0, read).unwrap();
        // The first new dump loads, then the second fails.
        let failed = window.advance(30.0, |i| {
            if i == 41 {
                Err("missing dump".into())
            } else {
                read(i)
            }
        });
        assert!(failed.is_err());
        assert_eq!(window.newest().0, 40);
        window.advance(30.0, read).unwrap();
        assert_eq!(
            window.frames.iter().map(|f| f.0).collect::<Vec<_>>(),
            [42, 41, 40]
        );
        window.advance(10.0, read).unwrap();
        assert_eq!(window.newest().0, 42);
    }
}
