//! Test the two discriminators proposed by S. Pantano: that a genuine transmembrane helix must
//! be long enough to cross the bilayer, and that prolines break an alpha-helix.
//!
//! For every annotated TRANSMEM segment we measure the sequence length, the prolines it contains,
//! the fraction of it that is actually helical in the model, the longest uninterrupted helical
//! run, and the end-to-end Calpha distance — the span the segment could physically cover.
//! The hydrophobic core of a membrane is about 30 A, which an alpha-helix covers at ~1.5 A per
//! residue, so roughly 20 consecutive helical residues are the minimum for a true crossing.
//!
//! helix_span   (no arguments; paths are the repository's own files)
use std::fs;

fn aa1(t: &str) -> char {
    const THREE: [&str; 20] = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
                               "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"];
    const ONE: &[u8] = b"ARNDCQEGHILKMFPSTWYV";
    THREE.iter().position(|x| *x == t).map(|i| ONE[i] as char).unwrap_or('X')
}

/// Calpha coordinates and the one-letter sequence of a single-chain model, by residue order.
fn read_model(path: &str) -> Option<(Vec<[f64; 3]>, Vec<u8>)> {
    let txt = fs::read_to_string(path).ok()?;
    let mut ca = Vec::new();
    let mut seq = Vec::new();
    for l in txt.lines() {
        if l.starts_with("ATOM") && l.len() > 54 && &l[12..16] == " CA " {
            let p = |i: usize| l[i..i + 8].trim().parse::<f64>().unwrap();
            ca.push([p(30), p(38), p(46)]);
            seq.push(aa1(l[17..20].trim()) as u8);
        }
    }
    (!ca.is_empty()).then_some((ca, seq))
}

fn main() {
    // (file, label, note, TRANSMEM ranges from the corresponding UniProt entry)
    let sets: Vec<(&str, &str, &str, Vec<(usize, usize)>)> = vec![
        ("data/membrane_controls/P29972.pdb", "AQP1", "TRANSMEM with experimental evidence",
         vec![(12, 29), (47, 65), (91, 109), (134, 153), (164, 181), (207, 224)]),
        ("data/membrane_controls/P11166.pdb", "GLUT1", "",
         vec![(12, 33), (67, 87), (91, 112), (121, 144), (156, 176), (186, 206),
              (272, 293), (307, 328), (335, 355), (366, 388), (402, 422), (430, 450)]),
        ("data/membrane_controls/P08183.pdb", "MDR1", "",
         vec![(45, 67), (117, 137), (187, 208), (216, 236), (293, 316), (331, 352),
              (712, 732), (757, 777), (833, 853), (855, 874), (935, 957), (974, 995)]),
        ("data/membrane_controls/Q9UNQ0.pdb", "ABCG2", "",
         vec![(396, 416), (429, 449), (478, 498), (507, 527), (536, 556), (631, 651)]),
        ("data/tmco6/AF-TMCO6.pdb", "TMCO6", "the two segments in question",
         vec![(338, 358), (386, 406)]),
    ];

    println!("protein\tsegment\tlen\tsequence\tPro\tPro_at\thelix%\tlongest_helix\tspan_A");
    let mut summary: Vec<(String, f64, f64, f64, usize, usize)> = Vec::new();

    for (path, label, note, segs) in &sets {
        let Some((ca, seq)) = read_model(path) else {
            eprintln!("missing {path}");
            continue;
        };
        let n = ca.len();
        let d = |i: usize, j: usize| ((0..3).map(|k| (ca[i][k] - ca[j][k]).powi(2)).sum::<f64>()).sqrt();
        // same alpha-helix criterion as plddt.rs: d(i,i+3) ~ 5.0-5.6 A, d(i,i+4) ~ 5.8-6.6 A
        let helix: Vec<bool> = (0..n).map(|i| {
            let ok = |s: usize| s + 4 < n && (4.6..5.8).contains(&d(s, s + 3)) && (5.6..6.9).contains(&d(s, s + 4));
            (i.saturating_sub(3)..=i).any(ok)
        }).collect();

        let (mut h_sum, mut run_sum, mut span_sum, mut pro_tot, mut nseg) = (0.0, 0.0, 0.0, 0, 0);
        for &(a, b) in segs {
            if b > n {
                eprintln!("{label} {a}-{b}: beyond the model ({n} residues)");
                continue;
            }
            let (i0, i1) = (a - 1, b - 1);
            let s = &seq[i0..=i1];
            let len = s.len();
            let pro: Vec<usize> = s.iter().enumerate().filter(|(_, c)| **c == b'P').map(|(k, _)| a + k).collect();
            let h = helix[i0..=i1].iter().filter(|x| **x).count();
            // longest uninterrupted helical run inside the segment
            let (mut run, mut best) = (0, 0);
            for k in i0..=i1 {
                run = if helix[k] { run + 1 } else { 0 };
                best = best.max(run);
            }
            let span = d(i0, i1);
            println!("{label}\t{a}-{b}\t{len}\t{}\t{}\t{}\t{:.0}\t{best}\t{span:.1}",
                     String::from_utf8_lossy(s), pro.len(),
                     if pro.is_empty() { "-".into() } else { pro.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(",") },
                     100.0 * h as f64 / len as f64);
            h_sum += 100.0 * h as f64 / len as f64;
            run_sum += best as f64;
            span_sum += span;
            pro_tot += pro.len();
            nseg += 1;
        }
        if nseg > 0 {
            let k = nseg as f64;
            summary.push((format!("{label}{}", if note.is_empty() { String::new() } else { format!(" ({note})") }),
                          h_sum / k, run_sum / k, span_sum / k, pro_tot, nseg));
        }
    }

    println!("\nprotein\tsegments\tmean_helix%\tmean_longest_helix\tmean_span_A\tsegments_with_Pro");
    for (label, h, run, span, pro, nseg) in &summary {
        println!("{label}\t{nseg}\t{h:.0}\t{run:.1}\t{span:.1}\t{pro}");
    }
    println!("\nA 30 A hydrophobic core needs ~20 consecutive helical residues (1.5 A per residue).");
}
