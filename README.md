# Numerical Analysis 2 (Giải tích số 2)

This repository contains Python implementations and reference documents for core algorithms in **Numerical Analysis**, including Horner's scheme, interpolation, least squares approximation, numerical differentiation/integration, eigenvalue problems, and methods for solving Ordinary & Partial Differential Equations (ODEs & PDEs).

---

## 📂 Repository Contents

### 1. Polynomial Evaluation & Root Finding
* **`horner.py`** – Implementation of Horner's method for efficient polynomial evaluation and synthetic division.
* **`newton.py`** – Newton-Raphson method for finding roots of nonlinear equations.

### 2. Interpolation & Curve Fitting
* **`noi_suy(canewton).py`** – Newton interpolation polynomial (divided differences / finite differences).
* **`noi_suy_nguoc.py`** – Inverse interpolation algorithm.
* **`binh_phuong_toi_thieu.py`** – Least Squares method for curve fitting and data approximation.

### 3. Numerical Differentiation & Integration
* **`dao_ham_p1_diem.py`** – Numerical differentiation formulas at discrete points.
* **`tich_phan.py`** – Numerical integration methods (Trapezoidal, Simpson's rule, etc.).

### 4. Ordinary Differential Equations (ODEs) & Boundary Value Problems
* **`giai_euler_chi_tiet.py`** – Detailed step-by-step Euler method for solving initial value problems.
* **`giai_rk (1).py`** – Runge-Kutta (RK) methods for solving ODEs.
* **`adams.py`** – Adams-Bashforth / Adams-Moulton predictor-corrector multistep methods.
* **`giai_bai_toan_bien (1).py`** – Numerical solver for Boundary Value Problems (BVPs).

### 5. Partial Differential Equations (PDEs) & Linear Algebra
* **`giai_sai_phan uxx.py`** – Finite difference method for second-order differential equations / PDEs.
* **`tri_rieng_luy_thua.py`** – Power iteration method for finding the dominant eigenvalue.
* **`tri_rieng_theo_sach (1).py`** – Eigenvalue computation following textbook algorithms.

### 6. Reference Documents & Notes
* **`THUẬT TOÁN SaiPhan_TruyDuoi.txt`** – Notes on the Finite Difference and Thomas (tridiagonal matrix / Truy đuổi) algorithm.
* **`Thuat_toan_Euler.pdf`** – Theory and steps for Euler's method.
* **`Thuat_toan_dao_ham.pdf`** – Reference guide for numerical differentiation.
* **`Thuat_toan_tich_phan.pdf`** – Reference guide for numerical integration.

---

## 🚀 How to Run

Make sure you have Python 3 installed on your machine. Run any script directly from the terminal:

```bash
python <filename>.py
