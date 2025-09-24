pub use crate::matrix::Matrix;
use rand::thread_rng;

static mut TEST_STATE:bool = false;

pub fn 
mult_naive (a: &Matrix, b: &Matrix) -> Matrix {
    if a.cols == b.rows {
        let m = a.rows;
        let n = b.cols;
        let p = a.cols;
        let mut c: Vec<f64> = Vec::with_capacity(m * n);

        for i in 0..m {
            for j in 0..n {
                let mut sum:f64 = 0.0;
                for k in 0..p {
                    sum += a.at(i, k) * b.at(k, j);
                }

                c.push(sum);
            }
        }

        return Matrix::with_vector(c, m, n);
    } else {
        panic!("Matrix sizes do not match");
    }
}

pub fn 
mult_transpose (a: &Matrix, b: &Matrix) -> Matrix {
    if a.cols == b.rows {
        let m = a.rows;
        let n = b.cols;
        let p = a.cols;
        let t = b.transpose();
        let mut c: Vec<f64> = Vec::with_capacity(m * n);

        for i in 0..m {
            for j in 0..n {
                let mut sum:f64 = 0.0;
                for k in 0..p {
                    sum += a.at(i, k) * t.at(j, k);
                }

                c.push(sum);
            }
        }

        return Matrix::with_vector(c, m, n);
    } else {
        panic!("Matrix sizes do not match");
    }
}

pub fn
mult_strassen (a: &Matrix, b: &Matrix) -> Matrix {

    if a.cols != b.rows {
        panic!("Matrix sizes do not match");
    }

    let mut max_dimension = a.rows;

    if a.cols >= a.rows && a.cols >= b.cols {
        max_dimension = a.cols;
    } else if b.rows >= b.cols && b.rows >= a.rows {
        max_dimension = b.rows;
    } else if b.cols >= b.rows && b.cols >= a.cols {
        max_dimension = b.cols;
    }

    if max_dimension % 2 == 1 {
        max_dimension += 1;
    }

    if a.is_square() && b.is_square() && a.rows == max_dimension {
        return _mult_strassen(&a, &b);
    } else {
        return _mult_strassen(
            &a.pad(max_dimension), 
            &b.pad(max_dimension)
        ).reduce(a.rows, a.rows);
    }
}

fn
_mult_strassen (a: &Matrix, b: &Matrix) -> Matrix {
    let m = a.rows / 2;

    let tl_row_start = 0;
    let tl_col_start = 0;

    let tr_row_start = 0;
    let tr_col_start = m;

    let bl_row_start = m;
    let bl_col_start = 0;

    let br_row_start = m;
    let br_col_start = m;

    let mut aa1 = Vec::with_capacity(m * m);
    let mut aa2 = Vec::with_capacity(m * m);
    let mut aa3 = Vec::with_capacity(m * m);
    let mut aa4 = Vec::with_capacity(m * m);
    let mut aa5 = Vec::with_capacity(m * m);
    let mut aa6 = Vec::with_capacity(m * m);
    let mut aa7 = Vec::with_capacity(m * m);

    let mut bb1 = Vec::with_capacity(m * m);
    let mut bb2 = Vec::with_capacity(m * m);
    let mut bb3 = Vec::with_capacity(m * m);
    let mut bb4 = Vec::with_capacity(m * m);
    let mut bb5 = Vec::with_capacity(m * m);
    let mut bb6 = Vec::with_capacity(m * m);
    let mut bb7 = Vec::with_capacity(m * m);

    submatrix_add (&mut aa1, a, tl_row_start, tl_col_start, br_row_start, br_col_start, m);
    submatrix_add (&mut aa2, a, bl_row_start, bl_col_start, br_row_start, br_col_start, m);
    submatrix_cpy (&mut aa3, a, tl_row_start, tl_col_start, m);
    submatrix_cpy (&mut aa4, a, br_row_start, br_col_start, m);
    submatrix_add (&mut aa5, a, tl_row_start, tl_col_start, tr_row_start, tr_col_start, m);
    submatrix_sub (&mut aa6, a, bl_row_start, bl_col_start, tl_row_start, tl_col_start, m);
    submatrix_sub (&mut aa7, a, tr_row_start, tr_col_start, br_row_start, br_col_start, m);

    submatrix_add (&mut bb1, b, tl_row_start, tl_col_start, br_row_start, br_col_start, m);
    submatrix_cpy (&mut bb2, b, tl_row_start, tl_col_start, m);
    submatrix_sub (&mut bb3, b, tr_row_start, tr_col_start, br_row_start, br_col_start, m);
    submatrix_sub (&mut bb4, b, bl_row_start, bl_col_start, tl_row_start, tl_col_start, m);
    submatrix_cpy (&mut bb5, b, br_row_start, br_col_start, m);
    submatrix_add (&mut bb6, b, tl_row_start, tl_col_start, tr_row_start, tr_col_start, m); 
    submatrix_add (&mut bb7, b, bl_row_start, bl_col_start, br_row_start, br_col_start, m);

    let mut m1 = mult_strassen(
        &mut Matrix::with_vector(aa1, m, m),
        &mut Matrix::with_vector(bb1, m, m)
    );

    let m2 = mult_strassen(
        &mut Matrix::with_vector(aa2, m, m),
        &mut Matrix::with_vector(bb2, m, m)
    );

    let m3 = mult_strassen(
        &mut Matrix::with_vector(aa3, m, m),
        &mut Matrix::with_vector(bb3, m, m)
    );

    let mut m4 = mult_strassen(
        &mut Matrix::with_vector(aa4, m, m),
        &mut Matrix::with_vector(bb4, m, m)
    );

    let mut m5 = mult_strassen(
        &mut Matrix::with_vector(aa5, m, m),
        &mut Matrix::with_vector(bb5, m, m)
    );

    let m6 = mult_strassen(
        &mut Matrix::with_vector(aa6, m, m),
        &mut Matrix::with_vector(bb6, m, m)
    );

    let mut m7 = mult_strassen(
        &mut Matrix::with_vector(aa7, m, m),
        &mut Matrix::with_vector(bb7, m, m)
    );

    let m11 = m7.sub(&m5).add(&m4).add(&m1);
    let m12 = m5.add(&m3);
    let m21 = m4.add(&m2);
    let m22 = m1.sub(&m2).add(&m3).add(&m6);

    return reconstitute(&m11, &m12, &m21, &m22, m, a.rows);
}

pub fn 
submatrix_add (c: &mut Vec<f64>, a: &Matrix, 
                a_row_start: usize, a_col_start: usize, 
                b_row_start: usize, b_col_start: usize,
                m: usize) {

    for i in 0..m {
        for j in 0..m {
            c.push(
                a.at(a_row_start + i, a_col_start + j) + 
                a.at(b_row_start + i, b_col_start + j)
            )
        }
    }
}

pub fn 
submatrix_sub (c: &mut Vec<f64>, a: &Matrix, 
                a_row_start: usize, a_col_start: usize, 
                b_row_start: usize, b_col_start: usize,
                m: usize) {
    
    for i in 0..m {
        for j in 0..m {
            c.push(
                a.at(a_row_start + i, a_col_start + j) - 
                a.at(b_row_start + i, b_col_start + j)
            )
        }
    }
}

pub fn 
submatrix_cpy (c: &mut Vec<f64>, a: &Matrix, 
               a_row_start: usize, a_col_start: usize, m: usize) {

    for i in 0..m {
        let indx = ((a_row_start + i) * a.cols) + a_col_start;
        c.extend_from_slice(&a.elements[indx..(indx + m)]);
    }
}

pub fn 
reconstitute (m11: &Matrix, m12: &Matrix, 
              m21: &Matrix, m22: &Matrix, 
              m: usize, n: usize) -> Matrix {
    
    let mut v:Vec<f64> = Vec::with_capacity(n * n);
    let mut indx: usize;

    for i in 0..m {
        indx = i * m;
        v.extend_from_slice(&m11.elements[indx..(indx + m)]);
        v.extend_from_slice(&m12.elements[indx..(indx + m)]);
    }

    for i in 0..m {
        indx = i * m;
        v.extend_from_slice(&m21.elements[indx..(indx + m)]);
        v.extend_from_slice(&m22.elements[indx..(indx + m)]);
    }

    return Matrix::with_vector(v, n, n);
}
