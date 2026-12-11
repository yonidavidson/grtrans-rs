use grtrans_transfer::odepack::{
    checkpoint::{CommonBlock, CommonBlocks, CommonLayout},
    SolverError,
};
use std::{
    fmt::Debug,
    str::{FromStr, Lines},
};

fn seeded<const R: usize, const I: usize>(offset: i32) -> CommonBlock<R, I> {
    CommonBlock {
        real: std::array::from_fn(|i| f64::from(offset) + (i + 1) as f64 * 0.125),
        integer: std::array::from_fn(|i| -offset - (i + 1) as i32),
    }
}
fn state(offset: i32) -> CommonBlocks {
    CommonBlocks {
        dls001: seeded(offset + 1000),
        dlss01: seeded(offset + 2000),
        dlsa01: seeded(offset + 3000),
        dlsr01: seeded(offset + 4000),
        dlpk01: seeded(offset + 5000),
        dls002: seeded(offset + 6000),
    }
}
fn row<T: FromStr>(lines: &mut Lines<'_>, label: &str) -> Vec<T>
where
    T::Err: Debug,
{
    let mut fields = lines.next().unwrap().split_whitespace();
    assert_eq!(fields.next(), Some(label));
    fields.map(|f| f.parse().unwrap()).collect()
}

#[test]
fn read_and_write_pinned_fortran_common_images_including_overlap_and_unused_words() {
    use CommonLayout::*;
    let fixture = include_str!("../../../reference/fixtures/fortran/ode_common_blocks.txt");
    for (layout, case) in [Dsrcom, Dsrcms, Dsrcma, Dsrcar, Dsrcpk, Dsrckr]
        .into_iter()
        .zip(fixture.split("case ").skip(1))
    {
        let mut lines = case.lines();
        lines.next().unwrap();
        let mut rsav = vec![-101.; 247];
        let mut isav = vec![-202; 73];
        layout.save(&state(0), &mut rsav, &mut isav).unwrap();
        assert_eq!(rsav, row::<f64>(&mut lines, "rsav"), "{layout:?}");
        assert_eq!(isav, row::<i32>(&mut lines, "isav"), "{layout:?}");
        let mut s = state(50000);
        layout.restore(&mut s, &rsav, &isav).unwrap();
        let reals = [
            &s.dls001.real[..],
            &s.dlss01.real,
            &s.dlsa01.real,
            &s.dlsr01.real,
            &s.dlpk01.real,
            &s.dls002.real,
        ]
        .concat();
        let integers = [
            &s.dls001.integer[..],
            &s.dlss01.integer,
            &s.dlsa01.integer,
            &s.dlsr01.integer,
            &s.dlpk01.integer,
            &s.dls002.integer,
        ]
        .concat();
        assert_eq!(reals, row::<f64>(&mut lines, "real"), "{layout:?}");
        assert_eq!(integers, row::<i32>(&mut lines, "integer"), "{layout:?}");
        let (nr, ni) = layout.lengths();
        for (r, i) in [(nr - 1, ni), (nr, ni - 1)] {
            let untouched = s.clone();
            assert_eq!(
                layout.restore(&mut s, &rsav[..r], &isav[..i]),
                Err(SolverError::InsufficientWorkspace)
            );
            assert_eq!(s, untouched);
            let (mut r, mut i) = (vec![99.; r], vec![88; i]);
            assert_eq!(
                layout.save(&s, &mut r, &mut i),
                Err(SolverError::InsufficientWorkspace)
            );
            assert!(r.iter().all(|&x| x == 99.) && i.iter().all(|&x| x == 88));
        }
    }
}
