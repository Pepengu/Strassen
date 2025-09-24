use std::fmt;

const EPSILON:f64 = 0.000001;

#[derive(Debug)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub n: usize,
    pub elements: Vec<f64>
}

impl Matrix {
    pub fn with_vector (elements: Vec<f64>, rows: usize, cols: usize) -> Matrix {
        if rows == 0 || cols == 0 {
            panic!("cannot create a null matrix");
        }

        Matrix {
            rows: rows,
            cols: cols,
            n: rows * cols,
            elements: elements
        }
    }

    pub fn new (rows: usize, cols: usize) -> Matrix {
        if rows == 0 || cols == 0 {
            panic!("cannot create a null matrix");
        }

        return Matrix::with_vector(vec![0.0; rows * cols], rows, cols);
    }

    pub fn copy (&self) -> Matrix {
        return Matrix::with_vector(self.elements.to_vec(), self.rows, self.cols);
    }

    #[inline]
    pub fn at (&self, i: usize, j: usize) -> f64 {
         unsafe {
            return *self.elements.get_unchecked(i * self.cols + j);
        }
    }

    #[inline]
    pub fn is_square (&self) -> bool {
        return self.rows == self.cols;
    }

    pub fn add (&mut self, b: &Matrix) -> &mut Matrix {
        if self.rows == b.rows && self.cols == b.cols {
            for i in 0..self.n {
                self.elements[i] += b.elements[i];
            }
        } else {
            panic!("matrices are not the same size! A: [{}, {}], B: [{}, {}]", self.rows, self.cols, b.rows, b.cols);
        }

        return self;
    }

    pub fn sub (&mut self, b: &Matrix) -> &mut Matrix {
        if self.rows == b.rows && self.cols == b.cols {
            for i in 0..self.n {
                self.elements[i] -= b.elements[i];
            }
        } else {
            panic!("matrices are not the same size! A: [{}, {}], B: [{}, {}]", self.rows, self.cols, b.rows, b.cols);
        }

        return self;
    }

    pub fn eq (&self, b: &Matrix) -> bool {
        if self.rows == b.rows && self.cols == b.cols {
            for i in 0..self.n {
                let delta = (self.elements[i] - b.elements[i]).abs();
                if delta > EPSILON {
                    return false;
                }
            }

            return true;
        } else {
            panic!("matrices are not the same size! A: [{}, {}], B: [{}, {}]", self.rows, self.cols, b.rows, b.cols);
        }
    }

    pub fn pad (&self, n: usize) -> Matrix {
        if n <= self.rows && n <= self.cols {
            return self.copy();
        } else {
            let mut v:Vec<f64> = Vec::with_capacity(n * n);

            for i in 0..self.rows {
                for j in 0..self.cols {
                    v.push(self.at(i, j));
                }

                for _ in self.cols..n {
                    v.push(0.0);
                }
            }

            for _ in self.rows..n {
                for _ in 0..n {
                    v.push(0.0);
                }
            }

            return Matrix::with_vector(v, n, n);
        }
    }

    pub fn reduce (&self, rows: usize, cols: usize) -> Matrix {

        if rows > self.rows || cols > self.cols {
            panic!("Tried to reduce self to larger dimensions");
        }

        let mut v:Vec<f64> = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            let indx = i * self.cols;
            v.extend_from_slice(&self.elements[indx..(indx + cols)])
        }
    
        return Matrix::with_vector(v, rows, cols);
    }

    pub fn transpose (&self) -> Matrix {
        let mut v:Vec<f64> = Vec::with_capacity(self.n);

        for i in 0..self.cols {
            for j in 0..self.rows {
                v.push(self.at(j, i));
            }
        }

        return Matrix::with_vector(v, self.cols, self.rows)
    }

    pub fn mult (&self, b: &Matrix, multipler: fn(&Matrix, &Matrix) -> Matrix) -> Matrix {
        return multipler(self, b);
    }
}

impl fmt::Display for Matrix {
    fn fmt (&self, f: &mut fmt::Formatter) -> fmt::Result {
        let array_string = self.elements.iter().map(|i| i.to_string()).collect::<Vec<String>>().join(", ");
        write!(f, "rows: {} cols: {} n: {} array: [{}]", self.rows, self.cols, self.n, array_string)
    }
}
