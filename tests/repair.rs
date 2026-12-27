#![allow(clippy::type_complexity)]

use lau_lie_algebra::*;

fn diagram(n: usize, edges: &[(usize, usize, u32)]) -> DynkinType {
    DynkinDiagram {
        nodes: n,
        edges: edges.to_vec(),
    }
    .classify()
}

#[test]
fn classification_does_not_depend_on_node_order() {
    // every relabelling of each diagram, by a fixed-seed shuffle
    let cases: Vec<(DynkinType, usize, Vec<(usize, usize, u32)>)> = vec![
        (DynkinType::B(4), 4, vec![(0, 1, 1), (1, 2, 1), (2, 3, 2)]),
        (DynkinType::F4, 4, vec![(0, 1, 1), (1, 2, 2), (2, 3, 1)]),
        (
            DynkinType::D(5),
            5,
            vec![(0, 1, 1), (1, 2, 1), (2, 3, 1), (2, 4, 1)],
        ),
        (
            DynkinType::E(6),
            6,
            vec![(0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (2, 5, 1)],
        ),
        (
            DynkinType::E(7),
            7,
            vec![
                (0, 1, 1),
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (4, 5, 1),
                (2, 6, 1),
            ],
        ),
        (
            DynkinType::Unknown,
            7,
            vec![
                (0, 1, 1),
                (1, 2, 1),
                (2, 3, 1),
                (3, 4, 1),
                (2, 5, 1),
                (5, 6, 1),
            ],
        ),
        (
            DynkinType::Unknown,
            4,
            vec![(0, 1, 1), (1, 2, 1), (2, 0, 1)],
        ),
    ];
    let mut seed = 5u64;
    for (want, n, edges) in cases {
        for _ in 0..50 {
            let mut p: Vec<usize> = (0..n).collect();
            for i in (1..n).rev() {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                p.swap(i, (seed >> 33) as usize % (i + 1));
            }
            let moved: Vec<_> = edges.iter().map(|&(a, b, m)| (p[a], p[b], m)).collect();
            assert_eq!(diagram(n, &moved), want, "{moved:?}");
        }
    }
}

#[test]
fn b2_with_the_long_root_first() {
    let roots = RootSystem {
        roots: vec![],
        simple_roots: vec![vec![1.0, -1.0], vec![0.0, 1.0]],
    };
    let swapped = RootSystem {
        roots: vec![],
        simple_roots: vec![vec![0.0, 1.0], vec![1.0, -1.0]],
    };
    assert_eq!(roots.weyl_group_size(), 8);
    assert_eq!(swapped.weyl_group_size(), 8);
}

#[test]
fn a_rotated_reducible_representation_is_reducible() {
    // one-dimensional algebra acting by a matrix with eigenvectors (1,1), (1,-1)
    let alg = LieAlgebra::new("u1", vec!["x".into()], vec![vec![vec![0.0]]]);
    let m = DenseMatrix::from_vec(vec![vec![0.0, 1.0], vec![1.0, 0.0]]);
    assert!(!LieRepresentation::new(alg, 2, vec![m]).is_irreducible());
}

#[test]
fn not_a_number_is_not_a_lie_algebra() {
    let c = vec![vec![vec![f64::NAN]]];
    let a = LieAlgebra::new("bad", vec!["x".into()], c);
    assert!(!a.verify_jacobi() && !a.verify_antisymmetry() && !a.is_abelian());
}

/// Group order by brute force: the orbit of a generic vector under the simple reflections.
fn orbit(simple: &[Vec<f64>]) -> usize {
    let dim = simple[0].len();
    // a strictly dominant-enough vector with no symmetry
    let start: Vec<f64> = (0..dim)
        .map(|i| 100.0 / (i + 1) as f64 + (i as f64).sqrt())
        .collect();
    let key = |v: &[f64]| -> Vec<i64> { v.iter().map(|x| (x * 1e6).round() as i64).collect() };
    let mut seen = std::collections::HashSet::from([key(&start)]);
    let mut todo = vec![start];
    while let Some(v) = todo.pop() {
        for a in simple {
            let k = 2.0 * a.iter().zip(&v).map(|(x, y)| x * y).sum::<f64>()
                / a.iter().map(|x| x * x).sum::<f64>();
            let w: Vec<f64> = v.iter().zip(a).map(|(x, y)| x - k * y).collect();
            if seen.insert(key(&w)) {
                todo.push(w);
            }
        }
    }
    seen.len()
}

#[test]
fn weyl_orders_match_the_reflection_orbit() {
    let b3 = vec![vec![1., -1., 0.], vec![0., 1., -1.], vec![0., 0., 1.]];
    let c3 = vec![vec![1., -1., 0.], vec![0., 1., -1.], vec![0., 0., 2.]];
    let d4 = vec![
        vec![1., -1., 0., 0.],
        vec![0., 1., -1., 0.],
        vec![0., 0., 1., -1.],
        vec![0., 0., 1., 1.],
    ];
    let f4 = vec![
        vec![0., 1., -1., 0.],
        vec![0., 0., 1., -1.],
        vec![0., 0., 0., 1.],
        vec![0.5, -0.5, -0.5, -0.5],
    ];
    for (mut simple, kind) in [
        (b3, DynkinType::B(3)),
        (c3, DynkinType::C(3)),
        (d4, DynkinType::D(4)),
        (f4, DynkinType::F4),
    ] {
        let want = orbit(&simple);
        for _ in 0..simple.len() {
            simple.rotate_left(1);
            let rs = RootSystem {
                roots: vec![],
                simple_roots: simple.clone(),
            };
            assert_eq!(rs.weyl_group_size(), want, "{simple:?}");
            assert_eq!(rs.dynkin_type(), kind, "{simple:?}");
        }
    }
}

#[test]
fn oversized_and_misshapen_input_does_not_panic() {
    assert!(!heisenberg(usize::MAX).verify_jacobi());
    assert!(!gl(100_000).is_semisimple());
    assert_eq!(sl_n_root_system(0).roots.len(), 0);
    assert!(sl2().bracket(&[1.0], &[1.0]).iter().all(|v| v.is_nan()));
    let a = DenseMatrix::from_vec(vec![vec![1.0, 2.0]]);
    assert!(a.determinant().is_nan() && a.get(5, 5).is_nan());
    assert!(serde_json::from_str::<DenseMatrix>(r#"{"rows":2,"cols":2,"data":[[1.0]]}"#).is_err());
}

#[test]
fn a_nan_or_zero_simple_root_has_no_type() {
    for root in [vec![f64::NAN, 1.0], vec![0.0, 0.0]] {
        let rs = lau_lie_algebra::RootSystem {
            roots: vec![],
            simple_roots: vec![root],
        };
        assert_eq!(rs.dynkin_type(), lau_lie_algebra::DynkinType::Unknown);
        assert_eq!(rs.weyl_group_size(), 0);
    }
}

#[test]
fn transposing_a_ragged_matrix_does_not_panic() {
    let m = lau_lie_algebra::DenseMatrix::from_vec(vec![vec![1.0, 2.0], vec![3.0]]);
    let t = m.transpose();
    assert_eq!(t.data[0], vec![1.0, 3.0]);
    assert!(t.data[1][1].is_nan());
}
