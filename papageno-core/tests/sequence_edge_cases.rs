//! Small, pure edge-case checks for `sequence.rs`'s encoding helpers and
//! `Bi` housekeeping functions -- byte-level and struct-level unit checks
//! against the public API, no FASTQ/real data involved.

use papageno_core::sequence::{bi_assign_center, bi_census, int2nt_byte, nt2int_byte, rc, Bi, Raw};

#[test]
fn nt2int_byte_passes_the_gap_glyph_through_unchanged() {
    assert_eq!(nt2int_byte(b'-'), b'-');
}

#[test]
fn nt2int_byte_maps_unknown_bytes_to_zero() {
    assert_eq!(nt2int_byte(b'X'), 0);
}

#[test]
fn int2nt_byte_passes_the_gap_glyph_through_unchanged() {
    assert_eq!(int2nt_byte(b'-'), b'-');
}

#[test]
fn int2nt_byte_maps_unknown_codes_to_zero() {
    assert_eq!(int2nt_byte(99), 0);
}

#[test]
fn int2nt_byte_decodes_n() {
    assert_eq!(int2nt_byte(5), b'N');
}

#[test]
fn rc_passes_non_acgt_bytes_through_unchanged() {
    assert_eq!(rc(b"N"), b"N");
}

fn raw(reads: u32, index: usize) -> Raw {
    Raw::new(vec![1, 2, 3, 4], None, reads, false, index)
}

fn bi(raws: Vec<usize>, reads: u64) -> Bi {
    Bi {
        raws,
        reads,
        self_lambda: 0.0,
        update_e: false,
        check_locks: false,
        comp: vec![],
        birth_type: 'I',
        birth_from: None,
        birth_pval: 0.0,
        birth_fold: 0.0,
        birth_e: 0.0,
        birth_comp: None,
    }
}

#[test]
fn bi_census_flags_update_e_when_the_stored_total_was_stale() {
    let raws = vec![raw(5, 0), raw(3, 1)];
    let mut b = bi(vec![0, 1], 999); // deliberately stale -- real total is 5+3=8
    bi_census(&mut b, &raws);
    assert!(b.update_e, "a stale stored total must flag update_e");
    assert_eq!(b.reads, 8);
}

#[test]
fn bi_census_leaves_update_e_alone_when_the_stored_total_already_matched() {
    let raws = vec![raw(5, 0), raw(3, 1)];
    let mut b = bi(vec![0, 1], 8);
    bi_census(&mut b, &raws);
    assert!(!b.update_e);
}

#[test]
#[should_panic(expected = "bi_assign_center invariant violated")]
fn bi_assign_center_panics_when_the_most_abundant_raw_is_not_at_position_zero() {
    // Deliberately out-of-order: raw 1 (reads=10) is more abundant than raw
    // 0 (reads=3), violating the pre-sorted-by-abundance-descending
    // invariant `bi_assign_center` requires (see its own doc).
    let mut raws = vec![raw(3, 0), raw(10, 1)];
    let mut b = bi(vec![0, 1], 13);
    bi_assign_center(&mut b, &mut raws);
}

#[test]
fn bi_assign_center_on_an_empty_cluster_does_not_panic() {
    // `center_idx` stays `None` when `bi.raws` is empty -- the invariant
    // assert must be skipped entirely rather than indexing `bi.raws[0]`.
    let mut raws: Vec<Raw> = vec![];
    let mut b = bi(vec![], 0);
    bi_assign_center(&mut b, &mut raws);
    assert!(b.check_locks);
}
