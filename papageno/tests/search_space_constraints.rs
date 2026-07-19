//! Hand-computed checks on the search-space constraint logic: the
//! feasibility bound must correctly account for `trimLeft` (dada2's
//! `truncLen` is measured from the *original*, pre-`trimLeft` read
//! position -- this session's established, previously-validated
//! understanding, see `port/README.md`), and every feasible candidate must
//! genuinely be able to reach across the declared amplicon length -- these
//! are the two pure functions `run_search` (see `search.rs`) leans on to
//! keep the black-box optimizer from ever wasting a real trial on a
//! genuinely-impossible candidate.
//!
//! Deliberately does **not** additionally require `min_overlap` bases of
//! margin beyond the amplicon length here (see `feasible_trunc_r_range`'s
//! doc in `search.rs` for why -- validated directly against real
//! production data that an earlier, stricter version excluded a
//! demonstrably better-performing real configuration).

use papageno::search::{feasible_trunc_r_range, single_end_feasible, FixedParams, SearchBounds};

fn fixed(trim_left_f: usize, trim_left_r: usize) -> FixedParams {
    FixedParams {
        trim_left_f,
        trim_left_r,
        max_ee_f: f64::INFINITY,
        max_ee_r: f64::INFINITY,
        min_overlap: 20,
        max_consist: 5,
        compute_chimera: true,
        paired: true,
    }
}

#[test]
fn overlap_bound_accounts_for_trim_left() {
    // amplicon_length=250, primers 15bp each side, 250bp reads.
    let bounds = SearchBounds {
        min_trunc: 0,
        max_trunc: 250,
        read_len_fwd: 250,
        read_len_rev: 250,
        amplicon_length: 250,
    };
    let fixed = fixed(15, 15);

    // trunc_f=200 -> usable_f = 200-15 = 185. Need usable_f+usable_r >= 250.
    // usable_r >= 65 -> trunc_r >= 65+15 = 80.
    let (min_r, max_r) =
        feasible_trunc_r_range(200, &bounds, &fixed, 0).expect("should be feasible");
    assert_eq!(min_r, 80);
    assert_eq!(max_r, 250);

    // Exactly the real-world case that motivated dropping the min_overlap
    // margin from this pruning check: trunc_f=140 with trim_left_f=15 ->
    // usable_f=125, usable_r needed=125 -> trunc_r>=140. Must be feasible
    // (this was wrongly excluded by an earlier, stricter version).
    let (min_r140, _) = feasible_trunc_r_range(140, &bounds, &fixed, 0)
        .expect("truncLen=140/140 must be reachable");
    assert!(
        min_r140 <= 140,
        "trunc_r=140 must fall within the feasible range, got min_r={min_r140}"
    );

    // trunc_f=10 -> usable_f = 0 (trim_left_f=15 exceeds it). Need
    // usable_r >= 250, i.e. trunc_r >= 265 -- beyond even the full 250bp
    // reverse read, so no trunc_r in range can reach across the amplicon.
    assert!(feasible_trunc_r_range(10, &bounds, &fixed, 0).is_none());
}

#[test]
fn every_trunc_f_in_range_yields_an_individually_feasible_trunc_r_range() {
    // Sweep every trunc_f at 1-base resolution (the tool's own search
    // granularity) and confirm any (min_r, max_r) returned actually
    // satisfies the overlap constraint at both endpoints.
    let bounds = SearchBounds {
        min_trunc: 1,
        max_trunc: 250,
        read_len_fwd: 250,
        read_len_rev: 250,
        amplicon_length: 250,
    };
    let fixed = fixed(15, 15);
    let mut any_feasible = false;
    for trunc_f in bounds.min_trunc..=bounds.max_trunc.min(bounds.read_len_fwd) {
        if let Some((min_r, max_r)) =
            feasible_trunc_r_range(trunc_f, &bounds, &fixed, bounds.min_trunc)
        {
            any_feasible = true;
            assert!(min_r <= max_r);
            for &trunc_r in &[min_r, max_r] {
                let usable = (trunc_f.saturating_sub(fixed.trim_left_f))
                    + (trunc_r.saturating_sub(fixed.trim_left_r));
                assert!(
                    usable >= bounds.amplicon_length,
                    "trunc_f={trunc_f} trunc_r={trunc_r} usable={usable} can't reach across the amplicon"
                );
            }
        }
    }
    assert!(
        any_feasible,
        "expected at least one feasible trunc_f in this range"
    );
}

#[test]
fn single_end_requires_full_amplicon_coverage_after_trim_left() {
    let amplicon_length = 250;
    let trim_left_f = 15;

    // Exactly enough (250 usable bases after a 15bp primer trim) is feasible...
    assert!(single_end_feasible(265, trim_left_f, amplicon_length));
    // ...one base short is not.
    assert!(!single_end_feasible(264, trim_left_f, amplicon_length));
    // A trunc_f shorter than the primer itself must not underflow/panic.
    assert!(!single_end_feasible(5, trim_left_f, amplicon_length));
}
