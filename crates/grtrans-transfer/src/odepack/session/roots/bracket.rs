//! Reverse-communication DROOTS event search.
use crate::odepack::SolverError;

/// Native JFLAG values 1, 2, 3 and 4, respectively.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RootAction<const G: usize> {
    Evaluate(f64),
    Located([bool; G]),
    AtEndpoint([bool; G]),
    NoRoot,
}

/// Search a bracket in integration order. Each endpoint carries all G event
/// values. Supply a new event vector each time the search requests a point.
#[derive(Clone)]
pub struct RootSearch<const G: usize> {
    left: f64,
    right: f64,
    gl: [f64; G],
    gr: [f64; G],
    hmin: f64,
    index: usize,
    alpha: f64,
    moved_right: bool,
    action: RootAction<G>,
}

// Choose the sign change with its estimated root closest to the left endpoint.
fn crossing<const G: usize>(left: &[f64; G], right: &[f64; G]) -> Option<usize> {
    let (mut largest, mut index) = (0., None);
    for i in 0..G {
        if right[i] != 0. && left[i].is_sign_negative() != right[i].is_sign_negative() {
            let fraction = (right[i] / (right[i] - left[i])).abs();
            if fraction > largest {
                largest = fraction;
                index = Some(i);
            }
        }
    }
    index
}

impl<const G: usize> RootSearch<G> {
    /// HMIN is the desired absolute bracket width. The search supports both
    /// directions. As in DROOTS, callers handle zeros at the starting endpoint.
    pub fn new(
        left: f64,
        right: f64,
        gl: [f64; G],
        gr: [f64; G],
        hmin: f64,
    ) -> Result<Self, SolverError> {
        if !left.is_finite()
            || !right.is_finite()
            || !(right - left).is_finite()
            || !hmin.is_finite()
            || hmin <= 0.
        {
            return Err(SolverError::InvalidInput);
        }
        if gl.iter().chain(&gr).any(|v| !v.is_finite()) {
            return Err(SolverError::EventFunction);
        }
        let mut search = Self {
            left,
            right,
            gl,
            gr,
            hmin,
            index: 0,
            alpha: 1.,
            moved_right: true,
            action: RootAction::NoRoot,
        };
        if let Some(index) = crossing(&gl, &gr) {
            search.index = index;
            search.next_point();
        } else if gr.contains(&0.) {
            search.action = RootAction::AtEndpoint(gr.map(|v| v == 0.));
        }
        Ok(search)
    }
    pub fn action(&self) -> RootAction<G> {
        self.action
    }
    pub fn left(&self) -> (f64, &[f64; G]) {
        (self.left, &self.gl)
    }
    pub fn right(&self) -> (f64, &[f64; G]) {
        (self.right, &self.gr)
    }

    /// Provide the event values at the point requested by Evaluate.
    pub fn supply(&mut self, gx: [f64; G]) -> Result<(), SolverError> {
        let RootAction::Evaluate(x) = self.action else {
            return Err(SolverError::InvalidInput);
        };
        if gx.iter().any(|v| !v.is_finite()) {
            return Err(SolverError::EventFunction);
        }
        let previous = self.moved_right;
        if let Some(index) = crossing(&self.gl, &gx) {
            self.index = index;
            self.right = x;
            self.gr = gx;
            self.moved_right = true;
        } else if gx.contains(&0.) {
            self.right = x;
            self.gr = gx;
            self.located();
            return Ok(());
        } else {
            self.left = x;
            self.gl = gx;
            self.moved_right = false;
        }
        if (self.right - self.left).abs() <= self.hmin {
            self.located();
        } else {
            self.alpha = if previous != self.moved_right {
                1.
            } else if self.moved_right {
                self.alpha * 0.5
            } else {
                self.alpha * 2.
            };
            self.next_point();
        }
        Ok(())
    }

    fn located(&mut self) {
        self.action = RootAction::Located(std::array::from_fn(|i| {
            self.gr[i] == 0. || self.gl[i].is_sign_negative() != self.gr[i].is_sign_negative()
        }));
    }
    fn next_point(&mut self) {
        let span = self.right - self.left;
        let (gl, gr) = (self.gl[self.index], self.gr[self.index]);
        let mut x = self.right - span * gr / (gr - self.alpha * gl);
        if !x.is_finite() {
            // The product span*gr can overflow even when the bracket is finite.
            x = self.left + 0.5 * span;
        }
        let length = span.abs() / self.hmin;
        let sub = if length <= 5. { 0.5 / length } else { 0.1 };
        if (x - self.left).abs() < 0.5 * self.hmin {
            x = self.left + sub * span;
        }
        if (self.right - x).abs() < 0.5 * self.hmin {
            x = self.right - sub * span;
        }
        // An adjacent floating-point endpoint cannot shrink the bracket.
        if x == self.left || x == self.right || span == 0. {
            self.located();
        } else {
            self.action = RootAction::Evaluate(x);
        }
    }
}
