//! DLSODAR event checking (DRCHEK) and modified secant search (DROOTS).
use super::{OdeSession, Options, SolverError, Task};
use crate::odepack::{Explicit, StepProblem, System};

#[derive(Clone, Debug)]
pub struct RootOutput<const N: usize, const G: usize> {
    pub time: f64,
    pub state: [f64; N],
    /// JROOT flags. All are false on an ordinary solver return.
    pub roots: [bool; G],
}

#[derive(Clone)]
pub struct Lsodar<const N: usize, const G: usize> {
    pub(in crate::odepack) solver: OdeSession<N>,
    left: f64,
    values: [f64; G],
    found: bool,
    last_return: f64,
    evaluations: usize,
}

fn event_values<const N: usize, const G: usize>(
    events: &impl Fn(f64, &[f64; N]) -> [f64; G],
    time: f64,
    y: &[f64; N],
    calls: &mut usize,
) -> Result<[f64; G], SolverError> {
    *calls += 1;
    let values = events(time, y);
    if values.iter().all(|v| v.is_finite()) {
        Ok(values)
    } else {
        Err(SolverError::EventFunction)
    }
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

impl<const N: usize, const G: usize> Lsodar<N, G> {
    pub fn new(
        system: &impl System<N>,
        events: &impl Fn(f64, &[f64; N]) -> [f64; G],
        start: f64,
        y: [f64; N],
        first_target: f64,
        rtol: [f64; N],
        atol: [f64; N],
        options: Options,
    ) -> Result<Self, SolverError> {
        let solver = OdeSession::new(system, start, y, first_target, rtol, atol, options)?;
        Self::from_solver(solver, events, start, y)
    }

    pub(in crate::odepack) fn from_solver(
        solver: OdeSession<N>,
        events: &impl Fn(f64, &[f64; N]) -> [f64; G],
        start: f64,
        y: [f64; N],
    ) -> Result<Self, SolverError> {
        let mut calls = 0;
        let mut left = start;
        let mut values = [0.; G];
        if G > 0 {
            values = event_values(events, start, &y, &mut calls)?;
            if values.contains(&0.) {
                let h = solver.state.h;
                let scale = (100. * f64::EPSILON * (start.abs() + h.abs()) / h.abs()).max(0.1);
                left += scale * h;
                let trial = std::array::from_fn(|i| y[i] + scale * solver.state.history[1][i]);
                values = event_values(events, left, &trial, &mut calls)?;
                if values.contains(&0.) {
                    return Err(SolverError::InitialRoot);
                }
            }
        }
        Ok(Self {
            solver,
            left,
            values,
            found: false,
            last_return: start,
            evaluations: calls,
        })
    }
    /// Set HMIN and order limits before starting integration.
    pub fn set_step_limits(
        &mut self,
        limits: crate::odepack::StepLimits,
    ) -> Result<(), SolverError> {
        self.solver.set_step_limits(limits)
    }
    /// Change the per-component tolerances for continuation.
    pub fn set_tolerances(&mut self, rtol: [f64; N], atol: [f64; N]) -> Result<(), SolverError> {
        self.solver.set_tolerances(rtol, atol)
    }
    /// Native IWORK(17:18), including three real words per event function.
    pub fn lsodar_work_lengths(&self) -> (usize, usize) {
        let (real, integer) = self.solver.lsoda_work_lengths().unwrap();
        (real + 3 * G, integer)
    }

    /// Apply DLSODAR's native LRW and LIW limits to this event session.
    pub fn set_lsodar_work_lengths(
        &mut self,
        real: usize,
        integer: usize,
    ) -> Result<(), SolverError> {
        self.solver
            .set_lsoda_work_lengths(real.saturating_sub(3 * G), integer)
    }

    /// Change DLSODAR step bounds, work limit and Jacobian layout on continuation.
    pub fn reconfigure_lsodar(
        &mut self,
        options: Options,
        min_step: f64,
    ) -> Result<(), SolverError> {
        self.solver.reconfigure_lsoda(options, min_step)
    }

    /// Continue the root search with fewer equations and the existing event functions.
    pub fn reduce_lsodar<const M: usize>(
        &self,
        options: Options,
        min_step: f64,
    ) -> Result<Lsodar<M, G>, SolverError> {
        Ok(self.retain_events(self.solver.reduce_lsoda(options, min_step)?))
    }

    pub(in crate::odepack) fn retain_events<const M: usize>(
        &self,
        solver: OdeSession<M>,
    ) -> Lsodar<M, G> {
        Lsodar {
            solver,
            left: self.left,
            values: self.values,
            found: self.found,
            last_return: self.last_return,
            evaluations: self.evaluations,
        }
    }

    /// Continue from the most recent root with H event functions. The next
    /// advance samples the new functions at that root and searches the
    /// remainder of the accepted step. Zero disables event detection.
    pub fn with_event_count<const H: usize>(&self) -> Result<Lsodar<N, H>, SolverError> {
        if !self.found {
            return Err(SolverError::InvalidInput);
        }
        let mut solver = self.solver.clone();
        if let Some((real, integer)) = solver.workspace_limit {
            let capacity = ((real + 3 * G).saturating_sub(3 * H), integer);
            solver.check_work_lengths(capacity)?;
            solver.workspace_limit = Some(capacity);
        }
        solver.restart_after_parameter_change();
        Ok(Lsodar {
            solver,
            left: self.left,
            values: [0.; H],
            found: true,
            last_return: self.last_return,
            evaluations: self.evaluations,
        })
    }

    pub fn solver(&self) -> &OdeSession<N> {
        &self.solver
    }
    pub fn event_evaluations(&self) -> usize {
        self.evaluations
    }
    fn hmin(&self) -> f64 {
        100. * f64::EPSILON * (self.solver.time().abs() + self.solver.state.h.abs())
    }
    fn state_at(&self, t: f64) -> Result<[f64; N], SolverError> {
        if t == self.solver.time() {
            Ok(self.solver.state.history[0])
        } else {
            self.solver.derivative(t, 0)
        }
    }
    fn search(
        &mut self,
        events: &impl Fn(f64, &[f64; N]) -> [f64; G],
        end: f64,
    ) -> Result<Option<RootOutput<N, G>>, SolverError> {
        let mut lo = self.left;
        let mut gl = self.values;
        let mut hi = end;
        let mut gh = event_values(events, hi, &self.state_at(hi)?, &mut self.evaluations)?;
        if let Some(mut index) = crossing(&gl, &gh) {
            let min = self.hmin();
            let mut alpha = 1.;
            let mut previous = None;
            let mut side = true;
            loop {
                alpha = if previous != Some(side) {
                    1.
                } else if side {
                    alpha * 0.5
                } else {
                    alpha * 2.
                };
                let mut x = hi - (hi - lo) * gh[index] / (gh[index] - alpha * gl[index]);
                let length = (hi - lo).abs() / min;
                let sub = if length <= 5. { 0.5 / length } else { 0.1 };
                if (x - lo).abs() < 0.5 * min {
                    x = lo + sub * (hi - lo);
                }
                if (hi - x).abs() < 0.5 * min {
                    x = hi - sub * (hi - lo);
                }
                // At adjacent floating-point endpoints the bracket is already resolved.
                if x == hi || x == lo {
                    break;
                }
                let gx = event_values(events, x, &self.state_at(x)?, &mut self.evaluations)?;
                previous = Some(side);
                if let Some(i) = crossing(&gl, &gx) {
                    index = i;
                    hi = x;
                    gh = gx;
                    side = true;
                } else if gx.contains(&0.) {
                    hi = x;
                    gh = gx;
                    break;
                } else {
                    lo = x;
                    gl = gx;
                    side = false;
                }
                if (hi - lo).abs() <= min {
                    break;
                }
            }
        }
        let roots = std::array::from_fn(|i| {
            gh[i] == 0. || gl[i].is_sign_negative() != gh[i].is_sign_negative()
        });
        self.left = hi;
        self.values = gh;
        self.found = roots.contains(&true);
        Ok(if self.found {
            Some(RootOutput {
                time: hi,
                state: self.state_at(hi)?,
                roots,
            })
        } else {
            None
        })
    }

    pub fn advance(
        &mut self,
        system: &impl System<N>,
        events: &impl Fn(f64, &[f64; N]) -> [f64; G],
        target: f64,
        task: Task,
    ) -> Result<RootOutput<N, G>, SolverError> {
        self.advance_for(&Explicit(system), events, target, task)
    }

    pub(in crate::odepack) fn advance_for(
        &mut self,
        problem: &impl StepProblem<N>,
        events: &impl Fn(f64, &[f64; N]) -> [f64; G],
        target: f64,
        task: Task,
    ) -> Result<RootOutput<N, G>, SolverError> {
        let output = self.advance_inner(problem, events, target, task)?;
        self.last_return = output.time;
        Ok(output)
    }

    fn advance_inner(
        &mut self,
        problem: &impl StepProblem<N>,
        events: &impl Fn(f64, &[f64; N]) -> [f64; G],
        target: f64,
        task: Task,
    ) -> Result<RootOutput<N, G>, SolverError> {
        let plain = |time, state| RootOutput {
            time,
            state,
            roots: [false; G],
        };
        let h = self.solver.state.h;
        let sign = h.signum();
        let prior = self.solver.steps();
        let one = matches!(task, Task::Step | Task::StepBefore(_));
        let stop_at_target = matches!(task, Task::At | Task::AtBefore(_));
        let barrier = match task {
            Task::AtBefore(t) | Task::StepBefore(t) => Some(t),
            _ => None,
        };
        if !target.is_finite()
            || (prior == 0 && (target - self.solver.time()) * sign < 0.)
            || barrier.is_some_and(|t| {
                !t.is_finite()
                    || (t - self.solver.time()) * sign < 0.
                    || ((!one || prior == 0) && (t - target) * sign < 0.)
            })
        {
            return Err(SolverError::InvalidInput);
        }
        let pending_step = self.found && self.left != self.solver.time();
        if G == 0 {
            self.found = false;
            if pending_step && one {
                let mesh = self.solver.time();
                let time = barrier
                    .filter(|&t| (t - mesh).abs() <= self.hmin())
                    .unwrap_or(mesh);
                return Ok(plain(time, self.solver.state.history[0]));
            }
            let (t, y) = self.solver.advance_problem(problem, target, task)?;
            return Ok(plain(t, y));
        }
        if self.found {
            let y = self.state_at(self.left)?;
            self.values = event_values(events, self.left, &y, &mut self.evaluations)?;
            self.found = false;
            if self.values.contains(&0.) {
                let dt = self.hmin().copysign(h);
                self.left += dt;
                let next = if (self.left - self.solver.time()) * sign >= 0. {
                    std::array::from_fn(|i| y[i] + (dt / h) * self.solver.state.history[1][i])
                } else {
                    self.state_at(self.left)?
                };
                self.values = event_values(events, self.left, &next, &mut self.evaluations)?;
                let roots = self.values.map(|g| g == 0.);
                if roots.contains(&true) {
                    self.found = true;
                    return Ok(RootOutput {
                        time: self.left,
                        state: next,
                        roots,
                    });
                }
            }
        }
        loop {
            let t = self.solver.time();
            let end = if stop_at_target && (t - target) * sign > 0. {
                target
            } else {
                t
            };
            // DRCHEK always samples a newly accepted mesh point. A rejected
            // initial step can place that point before the initial zero probe.
            let check = self.solver.steps() > prior || t != self.last_return;
            if check && (end == t || (end - self.left) * sign > 0.) {
                if let Some(root) = self.search(events, end)? {
                    return Ok(root);
                }
            }
            if !one && (t - target) * sign >= 0. {
                let (t, y) = self.solver.advance_problem(problem, target, task)?;
                return Ok(plain(t, y));
            }
            if let Some(limit) = barrier {
                if (t - limit).abs() <= self.hmin() {
                    return Ok(plain(limit, self.solver.state.history[0]));
                }
            }
            if one && (pending_step || self.solver.steps() > prior) {
                return Ok(plain(t, self.solver.state.history[0]));
            }
            if self.solver.steps() - prior >= self.solver.max_steps {
                return Err(SolverError::ExcessWork);
            }
            self.solver.advance_problem(
                problem,
                target,
                barrier.map_or(Task::Step, Task::StepBefore),
            )?;
        }
    }
}
