//! Machine constants and message controls in the GRTRANS copy of ODEPACK.
use std::ops::ControlFlow;

/// DUMSUM stores the addition at double precision.
pub const fn dumsum(a: f64, b: f64) -> f64 {
    a + b
}

/// DUMACH, evaluated with the native binary64 round-to-nearest convention.
pub const fn dumach() -> f64 {
    let mut increment = 0.5;
    while dumsum(1.0, increment) != 1.0 {
        increment *= 0.5;
    }
    2.0 * increment
}

pub const UNIT_ROUNDOFF: f64 = dumach();

/// IUMACH returns the default Fortran logical output unit.
pub const fn iumach() -> i32 {
    6
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MessageParameter {
    OutputUnit,
    PrintFlag,
}

/// The two saved IXSAV values. Each caller can own a separate set of controls.
#[derive(Clone, Debug)]
pub struct MessageControls {
    unit: i32,
    flag: i32,
}

impl Default for MessageControls {
    fn default() -> Self {
        Self {
            unit: iumach(),
            flag: 1,
        }
    }
}

impl MessageControls {
    /// IXSAV returns the previous value. A supplied replacement takes effect
    /// after the read. A saved unit of -1 resolves to IUMACH on the next read.
    pub fn ixsav(&mut self, parameter: MessageParameter, replacement: Option<i32>) -> i32 {
        let slot = match parameter {
            MessageParameter::OutputUnit => {
                if self.unit == -1 {
                    self.unit = iumach();
                }
                &mut self.unit
            }
            MessageParameter::PrintFlag => &mut self.flag,
        };
        let old = *slot;
        if let Some(value) = replacement {
            *slot = value;
        }
        old
    }

    /// XSETUN accepts positive output units.
    pub fn xsetun(&mut self, unit: i32) {
        if unit > 0 {
            self.ixsav(MessageParameter::OutputUnit, Some(unit));
        }
    }

    /// XSETF accepts zero (silent) or one (enabled).
    pub fn xsetf(&mut self, flag: i32) {
        if matches!(flag, 0 | 1) {
            self.ixsav(MessageParameter::PrintFlag, Some(flag));
        }
    }

    /// GRTRANS comments out all XERRWD writes, including the numeric payload.
    /// Break identifies the native level-2 STOP without terminating the caller.
    pub fn xerrwd(&mut self, level: i32) -> ControlFlow<()> {
        self.ixsav(MessageParameter::OutputUnit, None);
        if level == 2 {
            ControlFlow::Break(())
        } else {
            ControlFlow::Continue(())
        }
    }
}
