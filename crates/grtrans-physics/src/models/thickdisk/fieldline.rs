//! Native field-line dump output before conversion to camera interpolation variables.
use super::{
    coordinates::{radius, theta},
    DumpFormat, Header,
};
use crate::models::mckinney_grid::coordinates::jacobian;
use grtrans_core::{
    formatted::read_real_vec,
    four_vector::FourVector,
    kerr::{blmetric_cov, ksmetric_cov, uks2ubl},
};
use std::f64::consts::TAU;

#[derive(Clone, Copy, Debug)]
pub struct FieldlineCell {
    /// The native routine replaces the stored polar angle with the mapped angle.
    pub theta: f64,
    pub density: f64,
    pub pressure: f64,
    /// Contravariant vectors with the local Boyer–Lindquist metric assigned.
    pub velocity: FourVector,
    pub magnetic: FourVector,
}

#[derive(Clone, Debug)]
pub struct FieldlineDump {
    pub header: Header,
    pub cells: Vec<FieldlineCell>,
}

impl Header {
    pub(super) fn fieldline_cell(
        &self,
        words: [f32; 11],
        point: (f64, f64, f64, f64, f64),
        spin: f64,
        jonfix: bool,
    ) -> FieldlineCell {
        let (x, y, r, th, ph) = point;
        let [density, energy, _, _, tu, vr, vt, vp, br, bt, bp] = words.map(f64::from);
        let radial_break = self.map().radial_break();
        let mapped_radius = radius(x, radial_break);
        let [dr, tx, ty] = jacobian(x, y, radial_break, theta);
        let ks = ksmetric_cov(r, th, ph, spin);
        let transform =
            |t, vr, vt, vp| FourVector::new([t, dr * vr, tx * vr + ty * vt, TAU * vp], ks);
        let uks = transform(tu, tu * vr, tu * vt, tu * vp);
        let mut bks = transform(0., br, bt, bp);
        let b0 = bks.dot(&uks);
        bks.data[0] = b0;
        for q in 1..4 {
            bks.data[q] = (bks.data[q] + b0 * uks.data[q]) / tu;
        }
        let mut u = uks2ubl(&uks, mapped_radius, spin);
        let mut b = uks2ubl(&bks, mapped_radius, spin);
        let bl = blmetric_cov(r, th, spin);
        u.assign_metric(bl);
        b.assign_metric(bl);
        let mut rho = density;
        let mut pressure = f64::from(self.gamma - 1.) * energy;
        if jonfix {
            let w = ((9. - mapped_radius) / 9.).clamp(0., 1.);
            if b.norm_sq() / rho >= w * 30. + (1. - w) * 10. {
                rho = f64::from(1e-18_f32);
                pressure = rho;
            }
        }
        FieldlineCell {
            theta: th,
            density: rho,
            pressure,
            velocity: u,
            magnetic: b,
        }
    }
}

/// Read THICKDISK field-line data using the six coordinates of each grid cell
/// in radial-fastest order. Set jonfix to apply the native magnetization floor.
/// The timestamp is taken from the header. The native field-line routine leaves
/// its separate time argument unassigned.
pub fn read_fieldline_dump(
    data: &[u8],
    format: DumpFormat,
    coordinates: &[[f64; 6]],
    jonfix: bool,
) -> Result<FieldlineDump, String> {
    let mut body = data;
    let header = Header::read(&mut body)?;
    let count = header.count()?;
    if header.columns < 11 || coordinates.len() != count {
        return Err("THICKDISK field-line layout or grid size mismatch".into());
    }
    let radial_break = header.map().radial_break();
    let mut cells = Vec::new();
    let mut push = |words| {
        let [x, y, _, r, _, ph] = coordinates[cells.len()];
        let th = theta(y, radius(x, radial_break));
        cells.push(header.fieldline_cell(words, (x, y, r, th, ph), header.spin, jonfix));
    };
    match format {
        DumpFormat::Binary(order) => {
            let stride = header
                .columns
                .checked_mul(4)
                .ok_or("THICKDISK field-line stride overflow")?;
            let size = count
                .checked_mul(stride)
                .ok_or("THICKDISK field-line size overflow")?;
            let binary = data
                .get(header.legacy_header_length..)
                .and_then(|b| b.get(..size))
                .ok_or("truncated THICKDISK binary field-line dump")?;
            for row in binary.chunks_exact(stride) {
                let words = row.as_chunks::<4>().0;
                push(std::array::from_fn(|j| order.float32(words[j])));
            }
        }
        DumpFormat::Formatted => {
            let nx = header.dims[0];
            let width = header
                .columns
                .checked_mul(nx)
                .ok_or("THICKDISK slab length overflow")?;
            let mut slab = Vec::new();
            for _ in 0..count / nx {
                read_real_vec(&mut body, width, &mut slab)
                    .map_err(|e| format!("THICKDISK field-line dump: {e}"))?;
                for row in slab.chunks_exact(header.columns) {
                    push(std::array::from_fn(|j| row[j] as f32));
                }
            }
        }
    }
    Ok(FieldlineDump { header, cells })
}
