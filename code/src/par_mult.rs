pub use crate::matrix::Matrix;
pub use crate::mult::*;
use rand::thread_rng;
use threadpool::ThreadPool;
use std::sync::{Arc, Mutex};

static mut TEST_STATE:bool = false;

pub fn
mult_par_strassen (a: &Matrix, b: &Matrix) -> Matrix {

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

    let pool = ThreadPool::new(7);

    if a.is_square() && b.is_square() && a.rows == max_dimension {
        return _mult_par_strassen(&a, &b, &pool);
    } else {
        return _mult_par_strassen(
            &a.pad(max_dimension), 
            &b.pad(max_dimension),
            &pool
        ).reduce(a.rows, a.rows);
    }
}

fn
_mult_par_strassen (a: &Matrix, b: &Matrix, pool: &ThreadPool) -> Matrix {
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

    let async_m1 = _par_run_strassen(aa1, bb1, m, pool);
    let async_m2 = _par_run_strassen(aa2, bb2, m, pool);
    let async_m3 = _par_run_strassen(aa3, bb3, m, pool);
    let async_m4 = _par_run_strassen(aa4, bb4, m, pool);
    let async_m5 = _par_run_strassen(aa5, bb5, m, pool);
    let async_m6 = _par_run_strassen(aa6, bb6, m, pool);
    let async_m7 = _par_run_strassen(aa7, bb7, m, pool);

    pool.join();

    let mut m1 = Arc::try_unwrap(async_m1).ok().unwrap().into_inner().unwrap().unwrap();
    let m2 = Arc::try_unwrap(async_m2).ok().unwrap().into_inner().unwrap().unwrap();
    let m3 = Arc::try_unwrap(async_m3).ok().unwrap().into_inner().unwrap().unwrap();
    let mut m4 = Arc::try_unwrap(async_m4).ok().unwrap().into_inner().unwrap().unwrap();
    let mut m5 = Arc::try_unwrap(async_m5).ok().unwrap().into_inner().unwrap().unwrap();
    let m6 = Arc::try_unwrap(async_m6).ok().unwrap().into_inner().unwrap().unwrap();
    let mut m7 = Arc::try_unwrap(async_m7).ok().unwrap().into_inner().unwrap().unwrap();

    let m11 = m7.sub(&m5).add(&m4).add(&m1);
    let m12 = m5.add(&m3);
    let m21 = m4.add(&m2);
    let m22 = m1.sub(&m2).add(&m3).add(&m6);
    return reconstitute(&m11, &m12, &m21, &m22, m, a.rows);
}

fn 
_par_run_strassen (a: Vec<f64>, b: Vec<f64>, 
                   m: usize, pool: &ThreadPool) 
                     -> Arc<Mutex<Option<Matrix>>> {
    let m1: Arc<Mutex<Option<Matrix>>> = Arc::new(Mutex::new(None));
    let m1_clone = Arc::clone(&m1);
     
    pool.execute(move|| { 
        let result = mult_strassen(
            &mut Matrix::with_vector(a, m, m),
            &mut Matrix::with_vector(b, m, m)
        );
        
        *m1_clone.lock().unwrap() = Some(result);
    });

    return m1;
}
