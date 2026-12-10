use grtrans_transfer::odepack::SparseWorkspace;

/// An inactive matrix has no descriptor in the native fixture. All recorded
/// offsets and entries use the one-based indexing of the original workspace.
pub fn compare(work: SparseWorkspace, expected: &[f64]) {
    let mut values = vec![work.real_words, work.integer_words, work.history_offset];
    if let Some(shape) = work.structure {
        values.extend([shape.column_pointers_offset, shape.row_indices_offset]);
        values.extend(shape.column_pointers);
        values.extend(shape.row_indices);
    }
    assert_eq!(
        values.iter().map(|&v| v as f64).collect::<Vec<_>>(),
        expected[4..],
        "direction, phase, call, and dimension {:?}",
        &expected[..4]
    );
}
