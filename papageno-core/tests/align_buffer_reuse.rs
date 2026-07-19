//! Guards the `align.rs` thread-local scratch-buffer reuse optimization: the
//! `d`/`p` DP matrices are reused across calls without being re-zeroed (see
//! `with_scratch`'s doc comment in `src/align.rs` for why that's safe — every
//! cell is either written before being read within a call, or never read at
//! all). This test directly exercises the risk that optimization depends on:
//! that leftover content from a previous, differently-shaped call is never
//! observed. It does so by first "poisoning" the scratch buffer with an
//! unrelated, larger alignment, then comparing the poisoned-buffer result
//! against the identical call made in a freshly spawned thread (which starts
//! with a guaranteed-pristine, zero-initialized buffer, since the scratch
//! storage is thread-local).

use papageno_core::align::{build_score, nwalign_endsfree, nwalign_endsfree_homo};
mod common;
use common::RRng;

fn random_seq(rng: &mut RRng, len: usize) -> Vec<u8> {
    (0..len)
        .map(|_| 1 + (rng.unif_rand() * 4.0) as u8)
        .collect()
}

#[test]
fn nwalign_endsfree_unaffected_by_scratch_buffer_reuse() {
    let score = build_score(4, -4);
    let mut rng = RRng::new(20260715);

    for trial in 0..500 {
        let len1 = 10 + (rng.unif_rand() * 400.0) as usize;
        let len2 = 10 + (rng.unif_rand() * 400.0) as usize;
        let band = match trial % 5 {
            0 => 0,
            1 => 1,
            2 => 16,
            3 => 50,
            _ => 1000,
        };
        let s1 = random_seq(&mut rng, len1);
        let s2 = random_seq(&mut rng, len2);

        // Poison the current thread's scratch buffer with a large, differently
        // shaped alignment before the real call under test.
        let poison1 = random_seq(&mut rng, 600);
        let poison2 = random_seq(&mut rng, 600);
        let _ = nwalign_endsfree(&poison1, &poison2, &score, -4, 16);
        let _ = nwalign_endsfree_homo(&poison1, &poison2, &score, -4, -6, 16);

        let poisoned = nwalign_endsfree(&s1, &s2, &score, -4, band);
        let poisoned_homo = nwalign_endsfree_homo(&s1, &s2, &score, -4, -6, band);

        // Same inputs, but in a freshly spawned thread => guaranteed-zeroed
        // scratch buffer (thread-local, never touched before).
        let (s1c, s2c, scorec) = (s1.clone(), s2.clone(), score);
        let fresh = std::thread::spawn(move || nwalign_endsfree(&s1c, &s2c, &scorec, -4, band))
            .join()
            .unwrap();
        let (s1d, s2d, scored) = (s1.clone(), s2.clone(), score);
        let fresh_homo =
            std::thread::spawn(move || nwalign_endsfree_homo(&s1d, &s2d, &scored, -4, -6, band))
                .join()
                .unwrap();

        assert_eq!(
            poisoned, fresh,
            "trial {trial}: len1={len1} len2={len2} band={band}"
        );
        assert_eq!(
            poisoned_homo, fresh_homo,
            "trial {trial}: len1={len1} len2={len2} band={band} (homo)"
        );
    }
}
