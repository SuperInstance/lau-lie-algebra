use lau_lie_algebra::{heisenberg, sl2, sl_n_root_system, so3};
#[test]
fn killing_and_semisimple() {
    assert!(sl2().is_semisimple() && so3().is_semisimple());
    assert!(!heisenberg(2).is_semisimple());
    assert_eq!(heisenberg(2).center().len(), 1);
    assert!(heisenberg(2).is_nilpotent(5));
}
#[test]
fn jacobi_and_root_counts() {
    for g in [sl2(), so3(), heisenberg(3)] {
        assert!(g.verify_jacobi());
    }
    assert_eq!(sl_n_root_system(3).roots.len(), 6); // n(n-1)
    assert_eq!(sl_n_root_system(0).roots.len(), 0); // no underflow panic
}
