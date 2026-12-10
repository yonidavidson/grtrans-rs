use grtrans::driver::RadTrans;
use grtrans_transfer::Method;

#[test]
fn solver_storage_matches_native_initialization_and_release() {
    let records = include_str!("../../../reference/fixtures/fortran/rad_trans_state.txt");
    let mut lines = records.lines();
    let mut cases = 0;
    while let Some(header) = lines.next() {
        let (name, rest) = header.split_once(' ').unwrap();
        let fields: Vec<usize> = rest
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let [n, q, extra, flag, ename, npts, onpts, neq, rows, columns, has_diagnostics, count] =
            fields[..]
        else {
            panic!("invalid fixture header")
        };
        let mut state = RadTrans::with_diagnostics(name, n, q, extra == 1);
        assert_eq!(
            state.method,
            [
                Method::Lsoda,
                Method::Delo,
                Method::Formal,
                Method::LsodaSph
            ][flag]
        );
        assert_eq!(ename, 0);
        assert_eq!((state.npts, state.onpts, state.neq), (npts, onpts, neq));
        assert_eq!((state.neq, state.onpts), (rows, columns));
        assert_eq!(state.i, vec![0.0; rows * columns]);
        assert_eq!(usize::from(!state.diagnostics.is_empty()), has_diagnostics);
        assert_eq!(state.diagnostics, vec![0.0; count]);
        state.i.fill(37.);
        state.diagnostics.fill(91.);
        state.npts = n.saturating_sub(1);
        state.release();
        let cleanup: Vec<usize> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(cleanup, [0, 0, 0, 0, state.neq, state.onpts, state.npts]);
        assert!(state.i.is_empty() && state.diagnostics.is_empty());
        assert_eq!(state.method, Method::Lsoda);
        cases += 1;
    }
    assert_eq!(cases, 80);
}
