use milp_core::{Error, Model, Row, Variable};

fn model(cost: &[f64], rows: &[(&[f64], f64)]) -> Model {
    Model {
        variables: vec![
            Variable {
                lower: 0.,
                upper: 1.,
                integer: true
            };
            cost.len()
        ],
        cost: cost.to_vec(),
        rows: rows
            .iter()
            .map(|&(a, b)| Row { a: a.to_vec(), b })
            .collect(),
        quadratic: vec![],
    }
}
#[test]
fn shifted_domain_and_equality() {
    let mut m = model(
        &[2., -1.],
        &[(&[1., 1.], 0.), (&[-1., -1.], 0.), (&[-2., 1.], 5.)],
    );
    m.variables[0].lower = -4.;
    m.variables[1].upper = 5.;
    let s = m.solve(1).unwrap().unwrap();
    assert_eq!(s.x, [-1., 1.]);
    assert_eq!(s.objective, -3.);
}
#[test]
fn convex_mixed() {
    let mut m = model(&[-3., -1.], &[]);
    m.variables[0].upper = 2.;
    m.variables[1].integer = false;
    m.quadratic = vec![vec![2., 0.], vec![0., 2.]];
    let s = m.solve(2).unwrap().unwrap();
    assert!((s.objective + 2.25).abs() < 1e-6);
    assert!((s.x[1] - 0.5).abs() < 0.0004);
}
#[test]
fn invalid_input() {
    let mut m = model(&[1.], &[]);
    m.quadratic = vec![vec![-1.]];
    assert_eq!(m.solve(1).unwrap_err(), Error::NonConvex);
    m.cost[0] = f64::NAN;
    assert_eq!(m.solve(1).unwrap_err(), Error::InvalidModel);
}
#[test]
fn integral_infeasibility() {
    let m = model(&[0.; 3], &[(&[2.; 3], 3.), (&[-2.; 3], -3.)]);
    assert!(m.solve(2).unwrap().is_none());
}
#[test]
fn fixed_charge_flow() {
    let mut m = model(
        &[-2., -2., 3., 3.],
        &[
            (&[1., 1., 0., 0.], 10.),
            (&[1., 0., -7., 0.], 0.),
            (&[0., 1., 0., -7.], 0.),
        ],
    );
    for x in &mut m.variables[..2] {
        x.upper = 7.;
        x.integer = false;
    }
    for threads in [1, 4] {
        let s = m.solve(threads).unwrap().unwrap();
        assert!((s.objective + 14.).abs() < 1e-7);
    }
}
#[test]
fn parallel_packing() {
    let m = model(
        &[-9., -8., -7., -6., -5., -4., -3., -2.],
        &[
            (&[7., 6., 5., 4., 3., 2., 2., 1.], 11.),
            (&[2., 6., 4., 5., 2., 6., 1., 4.], 10.),
        ],
    );
    let opt = (0..256)
        .map(|bits| {
            (0..8)
                .map(|i| f64::from(bits & (1 << i) != 0))
                .collect::<Vec<_>>()
        })
        .filter(|x| {
            m.rows
                .iter()
                .all(|r| r.a.iter().zip(x).map(|(a, b)| a * b).sum::<f64>() <= r.b)
        })
        .map(|x| m.objective(&x))
        .fold(f64::INFINITY, f64::min);
    for t in [1, 2, 4] {
        assert_eq!(m.solve(t).unwrap().unwrap().objective, opt);
    }
}
