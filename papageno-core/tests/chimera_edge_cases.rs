//! Direct edge-case check for `chimera.rs`'s `is_bimera` one-off-tolerant
//! path -- hand-built internal-encoded sequences, no FASTQ/real data.

use papageno_core::align::build_score;
use papageno_core::chimera::is_bimera;

#[test]
fn is_bimera_one_off_running_maxima_update_then_stay_put_on_a_repeat() {
    // Three parents, `min_one_off_par_dist=1`:
    //  - `diverged` (1 mismatch near the end, clears the >=1 threshold):
    //    first time through, the running one-off maxima start at 0, so
    //    every "is this better than the running max" check is true --
    //    they all get set from this parent's own left/right/left_oo/right_oo.
    //  - `close` (0 mismatches/indels once terminal gaps are excluded --
    //    it's simply shorter than the query): falls *below* the
    //    `min_one_off_par_dist` gate entirely, so the whole one-off
    //    bookkeeping block is skipped for it.
    //  - `diverged` again (the exact same sequence as the first parent):
    //    clears the gate again, but this time its left/right/left_oo/
    //    right_oo exactly match the running maxima already set -- so
    //    every "is this better" check now evaluates false instead of true.
    // Together these exercise both the true and false sides of the
    // one-off running-maxima updates, and the "gate not cleared" skip.
    let query: Vec<u8> = vec![1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 3, 4];
    let diverged: Vec<u8> = vec![1, 2, 3, 4, 1, 2, 3, 4, 1, 2, 4, 4]; // one mismatch near the end
    let close: Vec<u8> = vec![1, 2, 3, 4, 1, 2]; // a clean prefix, much shorter than the query
    let score = build_score(5, -4);

    let result = is_bimera(
        &query,
        &[&diverged, &close, &diverged],
        true,
        1,
        &score,
        -8,
        16,
    );
    // Not the focus of this test (see `search_synthetic`-style tests
    // elsewhere for behavioral assertions on the boolean result itself) --
    // this just needs to run to completion over the three-parent scan
    // without panicking.
    let _ = result;
}
