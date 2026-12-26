#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
=====================================================================
  GIẢI BÀI TOÁN BIÊN BẰNG PHƯƠNG PHÁP SAI PHÂN  —  in lời giải kiểu bài thi
=====================================================================
  1) Bài toán biên PTVP cấp 2:
        -[p(x) u'(x)]' + q(x) u(x) = f(x),   x ∈ [a, b]
     Điều kiện biên mỗi đầu chọn loại 1 / 2 / 3  (=> có cả "hỗn hợp"):
        Loại 1:  u(a) = α                     u(b) = β
        Loại 2:  p(a)u'(a) = -μ1              p(b)u'(b) = -μ2
        Loại 3:  p(a)u'(a) - σ1 u(a) = -μ1    p(b)u'(b) - σ2 u(b) = -μ2
  2) Bài toán giá trị riêng:
        -[p(x) u']' + q(x) u = λ r(x) u,   u(a) = u(b) = 0
  3) Phương trình truyền nhiệt (parabolic):
        u_t - a·u_xx = f(t, x),  x ∈ [x0, xL], t ∈ [0, T]
        u(0, x) = φ(x),  u(t, x0) = g1(t),  u(t, xL) = g2(t)
     Sơ đồ: hiện / ẩn / Crank–Nicolson

  Chạy:   python giai_sai_phan.py
  Cần:    numpy  (khuyến nghị thêm sympy: pip install sympy)

  CÁCH NHẬP HÀM (có sympy):  viết như trên giấy
     t*x^2  hoặc  tx^2      t sin(t+x)      2t+1      e^(-t) sin(x)
     sin x  ,  exp(x) , ln(1+x) , sqrt(x) , pi , e
  (Không có sympy: phải viết dấu * đầy đủ, ví dụ  t*sin(t+x),  2*t+1)

  Lời giải được in ra màn hình và lưu vào file .txt; bảng nghiệm đầy đủ
  lưu ra file .csv (mở bằng Excel).
=====================================================================
"""
import sys
import os
import math
import datetime

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

try:
    import numpy as np
except ImportError:
    print("Cần cài numpy:  pip install numpy")
    sys.exit(1)

try:
    import sympy as sp
    from sympy.parsing.sympy_parser import (parse_expr, standard_transformations,
                                            implicit_multiplication_application,
                                            convert_xor)
    HAS_SYMPY = True
    _TRANS = standard_transformations + (implicit_multiplication_application, convert_xor)
except ImportError:
    HAS_SYMPY = False


# =====================================================================
#  TIỆN ÍCH: ghi lời giải, nhập liệu, đọc hàm, in bảng
# =====================================================================
class Report:
    """In ra màn hình đồng thời lưu lại để ghi ra file."""
    def __init__(self):
        self.lines = []

    def __call__(self, s=""):
        print(s)
        self.lines.append(str(s))

    def title(self, s):
        bar = "=" * 74
        self(""); self(bar); self("  " + s); self(bar)

    def step(self, s):
        self(""); self(s); self("-" * min(74, max(20, len(s))))

    def save(self, prefix):
        stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        path = f"{prefix}_{stamp}.txt"
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("\n".join(self.lines) + "\n")
        return path


def ask(prompt, default=None):
    tip = f" [{default}]" if default is not None else ""
    try:
        s = input(f"{prompt}{tip}: ").strip()
    except EOFError:
        s = ""
    if s == "" and default is not None:
        return str(default)
    return s


def _parse_sym(s, varnames):
    syms = {v: sp.Symbol(v) for v in varnames}
    local = dict(syms)
    local.update({"e": sp.E, "E": sp.E, "pi": sp.pi, "ln": sp.log})
    ex = parse_expr(s, local_dict=local, transformations=_TRANS)
    bad = ex.free_symbols - set(syms.values())
    if bad:
        raise ValueError(f"biến không hợp lệ: {', '.join(map(str, bad))} "
                         f"(chỉ được dùng: {', '.join(varnames) or 'hằng số'})")
    return ex, syms


_NP_NS = {k: getattr(np, k) for k in
          ["sin", "cos", "tan", "exp", "log", "sqrt", "abs", "sinh", "cosh", "tanh",
           "arcsin", "arccos", "arctan", "pi", "e"]}
_NP_NS.update({"ln": np.log, "asin": np.arcsin, "acos": np.arccos, "atan": np.arctan})


def ask_number(prompt, default=None):
    while True:
        s = ask(prompt, default)
        try:
            if HAS_SYMPY:
                ex, _ = _parse_sym(s, [])
                return float(ex.evalf())
            return float(eval(s.replace("^", "**"), {"__builtins__": {}}, dict(_NP_NS)))
        except Exception as err:
            print(f"   ! Không đọc được số '{s}': {err}. Nhập lại.")


def ask_int(prompt, default=None, lo=None, hi=None):
    while True:
        s = ask(prompt, default)
        try:
            v = int(s)
            if (lo is not None and v < lo) or (hi is not None and v > hi):
                raise ValueError
            return v
        except ValueError:
            print("   ! Nhập số nguyên hợp lệ.")


class Func:
    """Hàm số nhập từ bàn phím, gọi được với numpy array."""
    def __init__(self, text, varnames):
        self.varnames = varnames
        if HAS_SYMPY:
            ex, syms = _parse_sym(text, varnames)
            self.expr = ex
            self.text = str(ex).replace("**", "^")
            self._f = sp.lambdify([syms[v] for v in varnames], ex, "numpy")
        else:
            code = text.replace("^", "**")
            self.text = text
            ns = dict(_NP_NS)
            fn_src = f"lambda {', '.join(varnames)}: {code}"
            self._f = eval(fn_src, {"__builtins__": {}}, ns)
            # thử gọi
            self(*[np.array([0.5]) for _ in varnames])

    def __call__(self, *args):
        args = [np.asarray(a, dtype=float) for a in args]
        shape = np.broadcast(*args).shape if args else ()
        val = np.asarray(self._f(*args), dtype=float)
        return np.broadcast_to(val, shape).astype(float) if shape else float(val)

    def __str__(self):
        return self.text


def ask_func(prompt, varnames, default=None):
    while True:
        s = ask(prompt, default)
        if s == "":
            print("   ! Không được để trống.")
            continue
        try:
            return Func(s, varnames)
        except Exception as err:
            print(f"   ! Không đọc được hàm '{s}': {err}. Nhập lại.")


def ask_optional_func(prompt, varnames):
    s = ask(prompt + " (Enter = bỏ qua)", "")
    if s == "":
        return None
    try:
        return Func(s, varnames)
    except Exception as err:
        print(f"   ! Không đọc được ('{err}'), bỏ qua.")
        return None


def fmt(v, d=6):
    if isinstance(v, str):
        return v
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "-"
    av = abs(v)
    if av < 1e-13:
        v, av = 0.0, 0.0
    if av != 0 and (av < 10 ** (-d) or av >= 1e7):
        return f"{v:.{max(2, d - 2)}e}"
    s = f"{v:.{d}f}"
    if s.startswith("-") and float(s) == 0:
        s = s[1:]
    return s


def fg(v):
    """Số gọn cho đề bài (0, 2, 3.14159...)."""
    return f"{v:.6g}"


def table(R, headers, rows, d=6):
    cells = [[fmt(c, d) if not isinstance(c, str) else c for c in r] for r in rows]
    w = [len(h) for h in headers]
    for r in cells:
        for j, c in enumerate(r):
            w[j] = max(w[j], len(c))
    sep = "+" + "+".join("-" * (x + 2) for x in w) + "+"
    R(sep)
    R("| " + " | ".join(h.center(w[j]) for j, h in enumerate(headers)) + " |")
    R(sep.replace("-", "="))
    for r in cells:
        R("| " + " | ".join(c.rjust(w[j]) for j, c in enumerate(r)) + " |")
    R(sep)


def make_grid(a, b, h, name="x"):
    """Chia lưới đều; nếu (b-a)/h không nguyên thì làm tròn N và hiệu chỉnh h."""
    ratio = (b - a) / h
    N = int(round(ratio))
    note = None
    if N < 2:
        N = 2
    if abs(ratio - N) > 1e-9 * max(1.0, abs(ratio)):
        h_new = (b - a) / N
        note = (f"(b-a)/h = {ratio:.6f} không nguyên  =>  lấy N = {N}, "
                f"hiệu chỉnh bước {name}: h = (b-a)/N = {h_new:.10f}")
        h = h_new
    x = a + h * np.arange(N + 1)
    x[-1] = b
    return N, h, x, note


def pick_indices(grid, step_val, maxcount=None):
    """Chọn các nút gần với bội số của step_val nhất (để in bảng)."""
    a, b = grid[0], grid[-1]
    if step_val is None or step_val <= 0:
        return list(range(len(grid)))
    targets = np.arange(a, b + 1e-12, step_val)
    if abs(targets[-1] - b) > 1e-9 * max(1, abs(b)):
        targets = np.append(targets, b)
    idx = sorted(set(int(np.argmin(np.abs(grid - tv))) for tv in targets))
    return idx


def thomas(A, B, C, F, kap1, nu1, kap2, nu2):
    """
    Phương pháp truy đuổi cho hệ
        A_i u_{i-1} - B_i u_i + C_i u_{i+1} = -F_i ,  i = 1..N-1
        u_0 = κ1 u_1 + ν1 ,    u_N = κ2 u_{N-1} + ν2
    Công thức: u_i = α_{i+1} u_{i+1} + β_{i+1}
        α_1 = κ1, β_1 = ν1
        α_{i+1} = C_i / (B_i - A_i α_i),  β_{i+1} = (A_i β_i + F_i) / (B_i - A_i α_i)
        u_N = (ν2 + κ2 β_N) / (1 - κ2 α_N)
    A,B,C,F là mảng độ dài N+1 (chỉ dùng chỉ số 1..N-1).
    """
    N = len(B) - 1
    al = np.full(N + 1, np.nan)
    be = np.full(N + 1, np.nan)
    al[1], be[1] = kap1, nu1
    for i in range(1, N):
        den = B[i] - A[i] * al[i]
        al[i + 1] = C[i] / den
        be[i + 1] = (A[i] * be[i] + F[i]) / den
    u = np.zeros(N + 1)
    u[N] = (nu2 + kap2 * be[N]) / (1.0 - kap2 * al[N])
    for i in range(N - 1, -1, -1):
        u[i] = al[i + 1] * u[i + 1] + be[i + 1]
    return u, al, be


def rows_preview(n_total, head=6, tail=3, full=False):
    """Danh sách chỉ số dòng cần in (rút gọn nếu quá dài); None = dòng '...'."""
    if full or n_total <= head + tail + 1:
        return list(range(n_total))
    return list(range(head)) + [None] + list(range(n_total - tail, n_total))


def save_csv(prefix, header, data):
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    path = f"{prefix}_{stamp}.csv"
    with open(path, "w", encoding="utf-8-sig") as fh:
        fh.write(",".join(header) + "\n")
        for row in data:
            fh.write(",".join(f"{v:.10g}" for v in row) + "\n")
    return path


# =====================================================================
#  1) BÀI TOÁN BIÊN PTVP CẤP 2
# =====================================================================
def ask_bc(side):
    end = "a" if side == "L" else "b"
    k = "1" if side == "L" else "2"
    print(f"\n  Điều kiện biên tại x = {end}:")
    print(f"     1) Loại 1:  u({end}) = giá trị")
    print(f"     2) Loại 2:  p({end})u'({end}) = -μ{k}")
    print(f"     3) Loại 3:  p({end})u'({end}) - σ{k} u({end}) = -μ{k}")
    typ = ask_int("     Chọn loại", 1, 1, 3)
    if typ == 1:
        val = ask_number(f"     u({end}) =")
        return {"type": 1, "val": val}
    mu = ask_number(f"     μ{k} =")
    sig = 0.0
    if typ == 3:
        sig = ask_number(f"     σ{k} (≥ 0) =")
    return {"type": typ, "mu": mu, "sig": sig}


def bc_text(bc, side):
    end = "a" if side == "L" else "b"
    k = "1" if side == "L" else "2"
    if bc["type"] == 1:
        return f"u({end}) = {fmt(bc['val'])}   (loại 1)"
    if bc["type"] == 2:
        return f"p({end})u'({end}) = -μ{k},  μ{k} = {fmt(bc['mu'])}   (loại 2)"
    return (f"p({end})u'({end}) - σ{k}u({end}) = -μ{k},  σ{k} = {fmt(bc['sig'])}, "
            f"μ{k} = {fmt(bc['mu'])}   (loại 3)")


def solve_ode_core(p, q, f, a, b, N, bcL, bcR):
    h = (b - a) / N
    x = a + h * np.arange(N + 1); x[-1] = b
    ph = p(x[:-1] + h / 2)                      # ph[i] = p_{i+1/2}, i = 0..N-1
    qv, fv = q(x), f(x)
    A = np.zeros(N + 1); B = np.zeros(N + 1); C = np.zeros(N + 1); F = np.zeros(N + 1)
    for i in range(1, N):
        A[i] = ph[i - 1]
        C[i] = ph[i]
        B[i] = A[i] + C[i] + h * h * qv[i]
        F[i] = h * h * fv[i]
    info = {}
    if bcL["type"] == 1:
        k1, n1 = 0.0, bcL["val"]
    else:
        D0 = ph[0] + h * h * qv[0] / 2 + bcL["sig"] * h
        k1 = ph[0] / D0
        n1 = (h * h * fv[0] / 2 + bcL["mu"] * h) / D0
        info["D0"] = D0
    if bcR["type"] == 1:
        k2, n2 = 0.0, bcR["val"]
    else:
        DN = ph[N - 1] + h * h * qv[N] / 2 - bcR["sig"] * h
        k2 = ph[N - 1] / DN
        n2 = (h * h * fv[N] / 2 - bcR["mu"] * h) / DN
        info["DN"] = DN
    u, al, be = thomas(A, B, C, F, k1, n1, k2, n2)
    return dict(h=h, x=x, ph=ph, q=qv, f=fv, A=A, B=B, C=C, F=F,
                k1=k1, n1=n1, k2=k2, n2=n2, u=u, al=al, be=be, **info)


def full_matrix_check(S):
    """Giải lại bằng ma trận đầy đủ (numpy) để kiểm tra kết quả truy đuổi."""
    N = len(S["u"]) - 1
    M = np.zeros((N + 1, N + 1)); rhs = np.zeros(N + 1)
    M[0, 0] = 1; M[0, 1] = -S["k1"]; rhs[0] = S["n1"]
    for i in range(1, N):
        M[i, i - 1] = S["A"][i]; M[i, i] = -S["B"][i]; M[i, i + 1] = S["C"][i]
        rhs[i] = -S["F"][i]
    M[N, N] = 1; M[N, N - 1] = -S["k2"]; rhs[N] = S["n2"]
    return np.linalg.solve(M, rhs)


def module_ode(R, d):
    print("\n--- BÀI TOÁN BIÊN:  -[p(x)u']' + q(x)u = f(x),  x ∈ [a,b] ---")
    print("  (Nếu đề cho dạng u'' + ... hãy đưa về dạng trên; ví dụ u'' - u = -x  <=>  p=1, q=1, f=x)")
    p = ask_func("p(x) =", ["x"], "1")
    q = ask_func("q(x) =", ["x"], "0")
    f = ask_func("f(x) =", ["x"])
    a = ask_number("a =", 0)
    b = ask_number("b =", 1)
    h0 = ask_number("Bước lưới h =", 0.1)
    bcL = ask_bc("L")
    bcR = ask_bc("R")
    exact = ask_optional_func("Nghiệm đúng u(x) để so sánh", ["x"])
    full = ask("In đầy đủ mọi nút? (c/k)", "c" if (b - a) / h0 <= 30 else "k").lower().startswith("c")

    N, h, x, note = make_grid(a, b, h0)
    if not full:
        step_print = ask_number("  Khoảng in bảng nghiệm theo x (vd 0.1)", round((b - a) / 10, 6))
    S = solve_ode_core(p, q, f, a, b, N, bcL, bcR)
    u = S["u"]

    # ---------------- LỜI GIẢI ----------------
    R.title("LỜI GIẢI — BÀI TOÁN BIÊN BẰNG PHƯƠNG PHÁP SAI PHÂN")
    R("Bài toán:  -[p(x)u'(x)]' + q(x)u(x) = f(x),   x ∈ [%s, %s]" % (fg(a), fg(b)))
    R(f"   p(x) = {p},   q(x) = {q},   f(x) = {f}")
    R(f"   ĐK biên trái : {bc_text(bcL, 'L')}")
    R(f"   ĐK biên phải : {bc_text(bcR, 'R')}")

    R.step("Bước 1. Chia lưới")
    R(f"   x_i = a + i·h,  i = 0, 1, ..., N;   h = {fmt(h, 6)},  N = (b-a)/h = {N}")
    if note:
        R("   Lưu ý: " + note)
    R("   Ký hiệu: u_i ≈ u(x_i), p_{i±1/2} = p(x_i ± h/2), q_i = q(x_i), f_i = f(x_i).")

    R.step("Bước 2. Sai phân hóa phương trình tại các nút trong i = 1, ..., N-1")
    R("   Xấp xỉ [p u']' tại x_i bằng sai phân trung tâm bước h/2:")
    R("      [p u']'(x_i) ≈ [ p_{i+1/2}(u_{i+1} - u_i) - p_{i-1/2}(u_i - u_{i-1}) ] / h²   (sai số O(h²))")
    R("   Thay vào phương trình:")
    R("      [ p_{i+1/2}(u_{i+1} - u_i) - p_{i-1/2}(u_i - u_{i-1}) ] / h² - q_i u_i + f_i = 0")
    R("   <=>  A_i u_{i-1} - B_i u_i + C_i u_{i+1} = -F_i                          (1)")
    R("   với  A_i = p_{i-1/2},  C_i = p_{i+1/2},  B_i = p_{i-1/2} + p_{i+1/2} + h² q_i,  F_i = h² f_i")
    if N > 1:
        okstab = all(abs(S["B"][i]) >= abs(S["A"][i]) + abs(S["C"][i]) - 1e-14 for i in range(1, N))
        R("   Điều kiện ổn định của phép truy đuổi |B_i| ≥ |A_i| + |C_i|: "
          + ("THỎA MÃN (vì q_i ≥ 0, p > 0)." if okstab else "KHÔNG thỏa mãn ở một số nút — cần kiểm tra lại!"))

    R.step("Bước 3. Sai phân hóa điều kiện biên")
    # trái
    if bcL["type"] == 1:
        R(f"   Tại x = a:  u_0 = {fmt(bcL['val'], d)}   =>  κ1 = 0, ν1 = {fmt(bcL['val'], d)}")
    else:
        sig = bcL["sig"]
        R("   Tại x = a: dùng p_0u'_0 ≈ p_{1/2}u'_{1/2} - (h/2)[q_0u_0 - f_0],  u'_{1/2} ≈ (u_1 - u_0)/h")
        R("   => p_{1/2}(u_1 - u_0)/h - (h/2)[q_0u_0 - f_0]" + (" - σ1 u_0" if bcL["type"] == 3 else "")
          + " = -μ1")
        R("   <=> p_{1/2}u_1 - [p_{1/2} + h²q_0/2" + (" + σ1·h" if bcL["type"] == 3 else "")
          + "]u_0 = -h²f_0/2 - μ1·h")
        R(f"   Số liệu: p_(1/2) = {fmt(S['ph'][0], d)}, q_0 = {fmt(S['q'][0], d)}, f_0 = {fmt(S['f'][0], d)}"
          + (f", σ1 = {fmt(sig, d)}" if bcL["type"] == 3 else "") + f", μ1 = {fmt(bcL['mu'], d)}")
        R(f"   => u_0 = κ1·u_1 + ν1,  κ1 = p_(1/2)/D0 = {fmt(S['k1'], d)},  "
          f"ν1 = (h²f_0/2 + μ1·h)/D0 = {fmt(S['n1'], d)}   (D0 = {fmt(S['D0'], d)})")
    # phải
    if bcR["type"] == 1:
        R(f"   Tại x = b:  u_N = {fmt(bcR['val'], d)}   =>  κ2 = 0, ν2 = {fmt(bcR['val'], d)}")
    else:
        R("   Tại x = b: dùng p_Nu'_N ≈ p_{N-1/2}u'_{N-1/2} + (h/2)[q_Nu_N - f_N],  u'_{N-1/2} ≈ (u_N - u_{N-1})/h")
        R("   => p_{N-1/2}(u_N - u_{N-1})/h + (h/2)[q_Nu_N - f_N]" + (" - σ2 u_N" if bcR["type"] == 3 else "")
          + " = -μ2")
        R("   <=> [p_{N-1/2} + h²q_N/2" + (" - σ2·h" if bcR["type"] == 3 else "")
          + "]u_N - p_{N-1/2}u_{N-1} = h²f_N/2 - μ2·h")
        R(f"   Số liệu: p_(N-1/2) = {fmt(S['ph'][N-1], d)}, q_N = {fmt(S['q'][N], d)}, f_N = {fmt(S['f'][N], d)}"
          + (f", σ2 = {fmt(bcR['sig'], d)}" if bcR["type"] == 3 else "") + f", μ2 = {fmt(bcR['mu'], d)}")
        R(f"   => u_N = κ2·u_(N-1) + ν2,  κ2 = p_(N-1/2)/DN = {fmt(S['k2'], d)},  "
          f"ν2 = (h²f_N/2 - μ2·h)/DN = {fmt(S['n2'], d)}   (DN = {fmt(S['DN'], d)})")
        if abs(S["DN"]) < 1e-12:
            R("   !!! DN ≈ 0: hệ suy biến, kiểm tra lại dữ kiện.")
    if bcL["type"] == 3 or bcR["type"] == 3:
        R("   (Ghi chú: hệ số của σ là σ·h — do nhân hai vế với h; slide bài giảng viết thiếu h.)")

    R.step("Bước 4. Hệ phương trình ba đường chéo")
    R("   u_0 - κ1 u_1 = ν1;   A_i u_{i-1} - B_i u_i + C_i u_{i+1} = -F_i (i = 1..N-1);   -κ2 u_{N-1} + u_N = ν2")
    if N <= 8:
        R("   Dạng ma trận (số liệu):")
        M = np.zeros((N + 1, N + 1)); rhs = np.zeros(N + 1)
        M[0, 0] = 1; M[0, 1] = -S["k1"]; rhs[0] = S["n1"]
        for i in range(1, N):
            M[i, i-1] = S["A"][i]; M[i, i] = -S["B"][i]; M[i, i+1] = S["C"][i]; rhs[i] = -S["F"][i]
        M[N, N] = 1; M[N, N-1] = -S["k2"]; rhs[N] = S["n2"]
        for i in range(N + 1):
            R("   [ " + "  ".join(f"{fmt(M[i, j], 4):>9}" for j in range(N + 1)) + " ] "
              + f"[u_{i}]".ljust(7) + ("=" if i == N // 2 else " ") + f"  [ {fmt(rhs[i], d)} ]")

    R.step("Bước 5. Giải bằng phương pháp truy đuổi (thuận)")
    R("   Tìm nghiệm dạng u_i = α_{i+1}u_{i+1} + β_{i+1}:")
    R("      α_1 = κ1,  β_1 = ν1")
    R("      α_{i+1} = C_i / (B_i - A_i α_i),   β_{i+1} = (A_i β_i + F_i) / (B_i - A_i α_i),   i = 1..N-1")
    R(f"   α_1 = {fmt(S['al'][1], d)},  β_1 = {fmt(S['be'][1], d)}")
    hdr = ["i", "x_i", "A_i", "B_i", "C_i", "F_i", "α_(i+1)", "β_(i+1)"]
    rows = []
    idx_rows = list(range(1, N))
    for j in rows_preview(len(idx_rows), 8, 3, full):
        if j is None:
            rows.append(["..."] * len(hdr)); continue
        i = idx_rows[j]
        rows.append([str(i), S["x"][i], S["A"][i], S["B"][i], S["C"][i], S["F"][i],
                     S["al"][i + 1], S["be"][i + 1]])
    table(R, hdr, rows, d)

    R.step("Bước 6. Truy đuổi ngược")
    if bcR["type"] == 1:
        R(f"   u_N = {fmt(u[N], d)}  (điều kiện biên loại 1)")
    else:
        R("   Từ u_N = κ2 u_{N-1} + ν2 và u_{N-1} = α_N u_N + β_N:")
        R(f"   u_N = (ν2 + κ2 β_N)/(1 - κ2 α_N) = {fmt(u[N], d)}")
    R("   u_i = α_{i+1} u_{i+1} + β_{i+1},  i = N-1, ..., 0")

    R.step("KẾT QUẢ")
    if full:
        idx = list(range(N + 1))
    else:
        idx = pick_indices(x, step_print)
    hdr = ["i", "x_i", "u_i"]
    if exact is not None:
        ue = exact(x)
        hdr += ["u(x_i) đúng", "|sai số|"]
    rows = []
    for i in idx:
        r = [str(i), x[i], u[i]]
        if exact is not None:
            r += [ue[i], abs(u[i] - ue[i])]
        rows.append(r)
    table(R, hdr, rows, d)
    if exact is not None:
        R(f"   Sai số lớn nhất trên lưới: max|u_i - u(x_i)| = {fmt(float(np.max(np.abs(u - ue))), d)}")

    # kiểm tra
    uc = full_matrix_check(S)
    R("")
    R(f"Kiểm tra: giải lại hệ bằng ma trận đầy đủ, max|chênh lệch| = {np.max(np.abs(uc - u)):.2e}")
    S2 = solve_ode_core(p, q, f, a, b, 2 * N, bcL, bcR)
    runge = np.max(np.abs(S2["u"][::2] - u)) / 3
    R(f"Đánh giá sai số theo Runge (giải lại với h/2, sơ đồ cấp 2): "
      f"max|u_h - u_(h/2)|/3 ≈ {fmt(float(runge), d)}")
    csv = save_csv("ketqua_bai_toan_bien", ["i", "x_i", "u_i"],
                   [[i, x[i], u[i]] for i in range(N + 1)])
    R(f"(Bảng đầy đủ mọi nút đã lưu: {csv})")


# =====================================================================
#  2) BÀI TOÁN GIÁ TRỊ RIÊNG
# =====================================================================
def module_eigen(R, d):
    print("\n--- BÀI TOÁN GIÁ TRỊ RIÊNG:  -[p u']' + q u = λ r u,  u(a) = u(b) = 0 ---")
    p = ask_func("p(x) =", ["x"], "1")
    q = ask_func("q(x) =", ["x"], "0")
    r = ask_func("r(x) =", ["x"], "1")
    a = ask_number("a =", 0)
    b = ask_number("b =", 1)
    h0 = ask_number("Bước lưới h =", 0.1)
    nshow = ask_int("Số giá trị riêng nhỏ nhất cần in", 3, 1)
    exact = ask_optional_func("Công thức λ_n đúng theo n để so sánh (vd n^2, (n pi)^2)", ["n"])

    N, h, x, note = make_grid(a, b, h0)
    ph = p(x[:-1] + h / 2); qv = q(x); rv = r(x)
    if np.any(rv[1:N] <= 0):
        print("   ! r(x) phải > 0 trên (a,b).")
    n = N - 1
    A = np.array([ph[i - 1] for i in range(1, N)])
    C = np.array([ph[i] for i in range(1, N)])
    B = A + C + h * h * qv[1:N]
    D = h * h * rv[1:N]
    M = np.diag(B) - np.diag(C[:-1], 1) - np.diag(A[1:], -1)
    Dm = 1 / np.sqrt(D)
    Ssym = Dm[:, None] * M * Dm[None, :]
    Ssym = (Ssym + Ssym.T) / 2
    lam, Y = np.linalg.eigh(Ssym)
    V = Dm[:, None] * Y
    nshow = min(nshow, n)

    R.title("LỜI GIẢI — BÀI TOÁN GIÁ TRỊ RIÊNG BẰNG PHƯƠNG PHÁP SAI PHÂN")
    R(f"Bài toán:  -[p(x)u']' + q(x)u = λ r(x) u,  x ∈ [{fg(a)}, {fg(b)}],  u(a) = u(b) = 0")
    R(f"   p(x) = {p},  q(x) = {q},  r(x) = {r}")
    R.step("Bước 1. Chia lưới")
    R(f"   h = {fmt(h, 6)},  N = {N};  ẩn: u_1, ..., u_(N-1)  (u_0 = u_N = 0)")
    if note:
        R("   Lưu ý: " + note)
    R.step("Bước 2. Sai phân hóa")
    R("   A_i u_{i-1} - B_i u_i + C_i u_{i+1} = -λ h² r_i u_i,   i = 1..N-1")
    R("   A_i = p_{i-1/2},  C_i = p_{i+1/2},  B_i = p_{i-1/2} + p_{i+1/2} + h² q_i")
    R("   <=> A_i u_{i-1} + (-B_i + λh²r_i) u_i + C_i u_{i+1} = 0")
    R("   Dạng ma trận:  M u = λ D u,  M = tridiag(-A_i, B_i, -C_i),  D = diag(h² r_i)")
    R("   Vì A_{i+1} = C_i = p_{i+1/2} nên M đối xứng, D > 0  =>  các λ thực, dương (khi q ≥ 0).")
    R("   λ là nghiệm của det(M - λD) = 0.")
    hdr = ["i", "x_i", "A_i", "B_i", "C_i", "h²r_i"]
    rows = []
    for j in rows_preview(n, 8, 3, n <= 20):
        if j is None:
            rows.append(["..."] * 6); continue
        rows.append([str(j + 1), x[j + 1], A[j], B[j], C[j], D[j]])
    table(R, hdr, rows, d)
    if n <= 6:
        R("   Ma trận M:")
        for i in range(n):
            R("   [ " + "  ".join(f"{fmt(M[i, j], 4):>9}" for j in range(n)) + " ]")
    R.step("Bước 3. Giải bài toán trị riêng đại số")
    R("   Đặt y = D^(1/2) u  =>  D^(-1/2) M D^(-1/2) y = λ y  (ma trận đối xứng), giải bằng numpy.linalg.eigh.")
    hdr = ["k", "λ_k (sai phân)"]
    if exact is not None:
        hdr += ["λ_k đúng", "|sai số|"]
    rows = []
    for k in range(nshow):
        rr = [str(k + 1), lam[k]]
        if exact is not None:
            le = float(exact(np.array(k + 1.0)))
            rr += [le, abs(le - lam[k])]
        rows.append(rr)
    table(R, hdr, rows, d)
    v = V[:, 0]
    v = v / v[np.argmax(np.abs(v))]
    res = np.max(np.abs(M @ V[:, 0] - lam[0] * D * V[:, 0])) / np.max(np.abs(V[:, 0]))
    R(f"   Kiểm tra: max|M u - λ_1 D u| / max|u| = {res:.2e}")
    R.step("Hàm riêng ứng với λ_1 (chuẩn hóa max|u| = 1)")
    idx = pick_indices(x, (b - a) / 10) if N > 20 else list(range(N + 1))
    full_u = np.concatenate([[0.0], v, [0.0]])
    table(R, ["i", "x_i", "u_i"], [[str(i), x[i], full_u[i]] for i in idx], d)


# =====================================================================
#  3) PHƯƠNG TRÌNH TRUYỀN NHIỆT  u_t - a u_xx = f(t,x)
# =====================================================================
PRESETS = {
    "42a": dict(acoef="1", f="0", phi="sin(x)", g1="0", g2="0", x0="0", xL="pi", T="2",
                h="0.01", tau="0.01", exact="exp(-t)*sin(x)"),
    "42b": dict(acoef="1", f="t*x^2", phi="x", g1="t^2", g2="t^2", x0="0", xL="2", T="2",
                h="0.01", tau="0.01", exact=""),
    "42c": dict(acoef="1", f="t*sin(t+x)", phi="0", g1="2*t+1", g2="2*t+1", x0="0", xL="2", T="2",
                h="0.01", tau="0.01", exact=""),
}

SCHEMES = {1: ("hiện (explicit)", 0.0), 2: ("ẩn (implicit)", 1.0), 3: ("Crank–Nicolson", 0.5)}


def heat_solve(acoef, f, phi, g1, g2, x, t, theta):
    N = len(x) - 1; M = len(t) - 1
    h = x[1] - x[0]; tau = t[1] - t[0]
    r = acoef * tau / h ** 2
    U = np.zeros((M + 1, N + 1))
    U[0] = phi(x)
    log1 = None
    for k in range(M):
        uk = U[k]
        lap = np.zeros(N + 1)
        lap[1:N] = uk[2:] - 2 * uk[1:N] + uk[:-2]
        if theta == 0.0:
            fk = f(t[k], x)
            new = np.zeros(N + 1)
            new[1:N] = uk[1:N] + r * lap[1:N] + tau * fk[1:N]
            new[0] = g1(t[k + 1]); new[N] = g2(t[k + 1])
            U[k + 1] = new
            if k == 0:
                log1 = dict(f=fk)
            continue
        tf = t[k + 1] if theta == 1.0 else 0.5 * (t[k] + t[k + 1])
        fk = f(tf, x)
        A = np.full(N + 1, theta * r); C = np.full(N + 1, theta * r)
        B = np.full(N + 1, 1 + 2 * theta * r)
        F = uk + (1 - theta) * r * lap + tau * fk
        lb, rb = float(g1(t[k + 1])), float(g2(t[k + 1]))
        u, al, be = thomas(A, B, C, F, 0.0, lb, 0.0, rb)
        U[k + 1] = u
        if k == 0:
            log1 = dict(f=fk, F=F, al=al, be=be, A=A, B=B, C=C, lb=lb, rb=rb, tf=tf)
    return U, r, log1


def module_heat(R, d):
    print("\n--- PHƯƠNG TRÌNH TRUYỀN NHIỆT:  u_t - a·u_xx = f(t,x) ---")
    print("   Dữ liệu có sẵn: 42a, 42b, 42c  (Câu 42 trong đề). Enter = tự nhập.")
    pre = ask("Chọn dữ liệu có sẵn", "").lower().replace(" ", "")
    P = PRESETS.get(pre)
    g = (lambda key, dflt=None: P[key] if P else dflt)

    acoef = ask_number("Hệ số a (trong u_t - a·u_xx)", g("acoef", "1"))
    f = ask_func("f(t,x) =", ["t", "x"], g("f"))
    phi = ask_func("Điều kiện đầu  u(0,x) = φ(x) =", ["x"], g("phi"))
    x0 = ask_number("Đầu trái  x0 =", g("x0", "0"))
    xL = ask_number("Đầu phải  xL =", g("xL", "1"))
    g1 = ask_func(f"Biên trái   u(t,{fg(x0)}) = g1(t) =", ["t"], g("g1"))
    g2 = ask_func(f"Biên phải   u(t,{fg(xL)}) = g2(t) =", ["t"], g("g2"))
    T = ask_number("Thời gian cuối T =", g("T", "1"))
    h0 = ask_number("Bước không gian h =", g("h", "0.1"))
    tau0 = ask_number("Bước thời gian τ =", g("tau", "0.01"))
    if P and P["exact"]:
        exact = Func(P["exact"], ["t", "x"])
        print(f"   (Dữ liệu có sẵn kèm nghiệm đúng u = {exact} để so sánh)")
    else:
        exact = ask_optional_func("Nghiệm đúng u(t,x) để so sánh", ["t", "x"])

    N, h, x, noteh = make_grid(x0, xL, h0, "h")
    M, tau, t, notet = make_grid(0.0, T, tau0, "τ")
    r = acoef * tau / h ** 2
    print(f"\n   N = {N}, M = {M}, r = a·τ/h² = {r:.6g}")
    print("   Sơ đồ:  1) hiện   2) ẩn   3) Crank–Nicolson")
    dflt = 1 if r <= 0.5 else 2
    sch = ask_int("   Chọn sơ đồ", dflt, 1, 3)
    if sch == 1 and r > 0.5:
        print(f"   !!! r = {r:.4g} > 1/2: sơ đồ hiện KHÔNG ổn định, nghiệm sẽ bùng nổ.")
        if not ask("   Vẫn tiếp tục? (c/k)", "k").lower().startswith("c"):
            sch = 2
            print("   => Chuyển sang sơ đồ ẩn.")
    name, theta = SCHEMES[sch]
    xs = ask_number("Khoảng in theo x (vd 0.2)", round((xL - x0) / 10, 6) if N > 10 else h)
    ts = ask_number("Khoảng in theo t (vd 0.5)", round(T / 4, 6) if M > 8 else tau)
    showfull1 = ask("In đầy đủ mọi nút của lớp thời gian đầu tiên? (c/k)", "k").lower().startswith("c")

    U, r, L1 = heat_solve(acoef, f, phi, g1, g2, x, t, theta)

    # ---------------- LỜI GIẢI ----------------
    R.title("LỜI GIẢI — PHƯƠNG TRÌNH TRUYỀN NHIỆT BẰNG PHƯƠNG PHÁP SAI PHÂN")
    aT = "" if acoef == 1 else fg(acoef) + "·"
    R(f"Bài toán:  u_t - {aT}u_xx = f(t,x),   x ∈ [{fg(x0)}, {fg(xL)}],  t ∈ [0, {fg(T)}]")
    R(f"   f(t,x) = {f}")
    R(f"   u(0,x) = {phi},   u(t,{fg(x0)}) = {g1},   u(t,{fg(xL)}) = {g2}")
    R(f"   Bước lưới: h = {fmt(h0, 6)}, τ = {fmt(tau0, 6)}")

    R.step("Bước 1. Lưới sai phân")
    R(f"   x_i = x0 + i·h,  i = 0..N,  h = {fmt(h, 8)},  N = {N}")
    R(f"   t_k = k·τ,       k = 0..M,  τ = {fmt(tau, 8)},  M = {M}")
    for nt in (noteh, notet):
        if nt:
            R("   Lưu ý: " + nt)
    R("   Ký hiệu u_i^k ≈ u(t_k, x_i),  f_i^k = f(t_k, x_i).")
    R(f"   Tham số lưới  r = a·τ/h² = {fg(acoef)}·{fg(tau)}/{fg(h)}² = {fmt(r, 6)}")

    R.step(f"Bước 2. Xây dựng sơ đồ sai phân — sơ đồ {name}")
    R("   Xấp xỉ:  u_t(t,x_i) ≈ (u_i^{k+1} - u_i^k)/τ,")
    R("            u_xx ≈ Λu_i = (u_{i+1} - 2u_i + u_{i-1})/h²   (sai số O(h²))")
    if theta == 0.0:
        R("   Sơ đồ hiện:  (u_i^{k+1} - u_i^k)/τ = a·(u_{i+1}^k - 2u_i^k + u_{i-1}^k)/h² + f_i^k")
        R("   <=>  u_i^{k+1} = r·u_{i-1}^k + (1 - 2r)·u_i^k + r·u_{i+1}^k + τ·f_i^k,   i = 1..N-1")
        R("   Sai số xấp xỉ O(τ + h²).  Ổn định khi và chỉ khi r ≤ 1/2.")
        R(f"   Ở đây r = {fmt(r, 6)} " + ("≤ 1/2  =>  sơ đồ ổn định." if r <= 0.5 else
                                         "> 1/2  =>  sơ đồ KHÔNG ổn định (kết quả không tin cậy)!"))
    else:
        if theta == 1.0:
            R("   Sơ đồ ẩn:  (u_i^{k+1} - u_i^k)/τ = a·(u_{i+1}^{k+1} - 2u_i^{k+1} + u_{i-1}^{k+1})/h² + f_i^{k+1}")
            R("   <=>  r·u_{i-1}^{k+1} - (1 + 2r)·u_i^{k+1} + r·u_{i+1}^{k+1} = -(u_i^k + τ·f_i^{k+1})")
            R("   Sai số xấp xỉ O(τ + h²).  Sơ đồ ổn định tuyệt đối (với mọi r > 0).")
            R("   Đặt  A_i = C_i = r,  B_i = 1 + 2r,  F_i = u_i^k + τ·f_i^{k+1}")
        else:
            R("   Sơ đồ Crank–Nicolson:")
            R("     (u_i^{k+1} - u_i^k)/τ = (a/2)·[Λu_i^{k+1} + Λu_i^k] + f_i^{k+1/2},  f_i^{k+1/2} = f(t_k + τ/2, x_i)")
            R("   <=>  (r/2)u_{i-1}^{k+1} - (1 + r)u_i^{k+1} + (r/2)u_{i+1}^{k+1}")
            R("            = -[ (r/2)u_{i-1}^k + (1 - r)u_i^k + (r/2)u_{i+1}^k + τ·f_i^{k+1/2} ]")
            R("   Sai số xấp xỉ O(τ² + h²).  Sơ đồ ổn định tuyệt đối.")
            R("   Đặt  A_i = C_i = r/2,  B_i = 1 + r,  F_i = (r/2)u_{i-1}^k + (1 - r)u_i^k + (r/2)u_{i+1}^k + τ·f_i^{k+1/2}")
        R("   Mỗi lớp thời gian là hệ ba đường chéo:")
        R("        A_i u_{i-1}^{k+1} - B_i u_i^{k+1} + C_i u_{i+1}^{k+1} = -F_i,   i = 1..N-1")
        R("        u_0^{k+1} = g1(t_{k+1}),   u_N^{k+1} = g2(t_{k+1})")
        R(f"   Số liệu: A_i = C_i = {fmt(L1['A'][1], d)},  B_i = {fmt(L1['B'][1], d)}  "
          f"=>  |B_i| > |A_i| + |C_i|: chéo trội, truy đuổi ổn định.")
        R("   Giải bằng phương pháp truy đuổi:  u_i = α_{i+1}u_{i+1} + β_{i+1}")
        R("        α_1 = 0,  β_1 = g1(t_{k+1})")
        R("        α_{i+1} = C_i/(B_i - A_iα_i),   β_{i+1} = (A_iβ_i + F_i)/(B_i - A_iα_i)")
        R("        u_N = g2(t_{k+1}),   u_i = α_{i+1}u_{i+1} + β_{i+1}  (i = N-1..1)")

    R.step("Bước 3. Điều kiện đầu và điều kiện biên rời rạc")
    R(f"   u_i^0 = φ(x_i) = {phi} tại x_i,   i = 0..N")
    R(f"   u_0^k = g1(t_k) = {g1},   u_N^k = g2(t_k) = {g2},   k = 1..M")
    c1 = float(phi(np.array([x0]))[0]) - float(g1(0.0))
    c2 = float(phi(np.array([xL]))[0]) - float(g2(0.0))
    if abs(c1) > 1e-12 or abs(c2) > 1e-12:
        R("   Nhận xét: điều kiện đầu và điều kiện biên KHÔNG khớp tại góc t = 0:")
        if abs(c1) > 1e-12:
            R(f"      φ({fg(x0)}) = {fmt(phi(np.array([x0]))[0], d)}  ≠  g1(0) = {fmt(g1(0.0), d)}")
        if abs(c2) > 1e-12:
            R(f"      φ({fg(xL)}) = {fmt(phi(np.array([xL]))[0], d)}  ≠  g2(0) = {fmt(g2(0.0), d)}")
        R("      Quy ước: tại t = 0 lấy theo điều kiện đầu u_i^0 = φ(x_i); từ k ≥ 1 lấy theo điều kiện biên.")
        R("      (Gần các góc này nghiệm có lớp biên, sai số lớn hơn ở vài bước thời gian đầu.)")
    else:
        R("   Điều kiện đầu và biên khớp nhau tại các góc (φ(x0) = g1(0), φ(xL) = g2(0)).")

    R.step("Bước 4. Tính lớp thời gian thứ nhất (k = 0 → 1, t_1 = %s)" % fmt(t[1], 6))
    ids = list(range(1, N))
    sel = rows_preview(len(ids), 6, 3, showfull1)
    if theta == 0.0:
        R("   u_i^1 = r·u_{i-1}^0 + (1-2r)·u_i^0 + r·u_{i+1}^0 + τ·f_i^0")
        hdr = ["i", "x_i", "u_i^0", "f_i^0", "u_i^1"]
        rows = []
        for j in sel:
            if j is None:
                rows.append(["..."] * len(hdr)); continue
            i = ids[j]
            rows.append([str(i), x[i], U[0, i], L1["f"][i], U[1, i]])
        table(R, hdr, rows, d)
    else:
        R(f"   β_1 = u_0^1 = g1(t_1) = {fmt(L1['lb'], d)},  α_1 = 0;   u_N^1 = g2(t_1) = {fmt(L1['rb'], d)}")
        fl = "f_i^1" if theta == 1.0 else "f_i^(1/2)"
        hdr = ["i", "x_i", "u_i^0", fl, "F_i", "α_(i+1)", "β_(i+1)", "u_i^1"]
        rows = []
        for j in sel:
            if j is None:
                rows.append(["..."] * len(hdr)); continue
            i = ids[j]
            rows.append([str(i), x[i], U[0, i], L1["f"][i], L1["F"][i],
                         L1["al"][i + 1], L1["be"][i + 1], U[1, i]])
        table(R, hdr, rows, d)
    R("   Lặp lại quá trình trên cho k = 1, 2, ..., M-1 ta được nghiệm trên toàn lưới.")

    R.step("Bước 5. KẾT QUẢ  u(t_k, x_i)")
    ix = pick_indices(x, xs)
    it = pick_indices(t, ts)
    if len(it) > 9:
        it = [it[int(round(j))] for j in np.linspace(0, len(it) - 1, 9)]
    hdr = ["x_i"] + [f"t={fg(t[k])}" for k in it]
    rows = [[x[i]] + [U[k, i] for k in it] for i in ix]
    table(R, hdr, rows, d)

    if exact is not None:
        TT, XX = np.meshgrid(t, x, indexing="ij")
        UE = exact(TT, XX)
        R("")
        R("   Nghiệm đúng tại các điểm trên:")
        table(R, hdr, [[x[i]] + [UE[k, i] for k in it] for i in ix], d)
        R("   Sai số |u_i^k - u(t_k,x_i)|:")
        table(R, hdr, [[x[i]] + [abs(U[k, i] - UE[k, i]) for k in it] for i in ix], d)
        R(f"   Sai số lớn nhất trên toàn lưới: {fmt(float(np.max(np.abs(U - UE))), d)}")

    R.step("Nhận xét")
    if theta == 0.0:
        R(f"   Sơ đồ hiện, sai số O(τ + h²), r = {fmt(r, 4)}"
          + (" ≤ 1/2 nên ổn định." if r <= 0.5 else " > 1/2 nên không ổn định."))
    elif theta == 1.0:
        R(f"   Sơ đồ ẩn ổn định với mọi r (ở đây r = {fmt(r, 4)}), sai số O(τ + h²).")
        if r > 0.5:
            R("   Với bước lưới đã cho r > 1/2 nên KHÔNG dùng được sơ đồ hiện — phải dùng sơ đồ ẩn hoặc Crank–Nicolson.")
    else:
        R(f"   Sơ đồ Crank–Nicolson ổn định với mọi r (r = {fmt(r, 4)}), sai số O(τ² + h²).")
    if not np.all(np.isfinite(U)):
        R("   !!! Nghiệm chứa giá trị vô hạn/NaN — sơ đồ không ổn định.")

    csv = save_csv("ketqua_truyen_nhiet", ["t \\ x"] + [f"{v:.6g}" for v in x],
                   [[t[k]] + list(U[k]) for k in range(M + 1)])
    R(f"(Bảng nghiệm đầy đủ (M+1)×(N+1) = {M + 1}×{N + 1} đã lưu: {csv})")


# =====================================================================
#  MAIN
# =====================================================================
def main():
    print(__doc__)
    if not HAS_SYMPY:
        print("  (Chưa có sympy — nhập hàm phải ghi rõ dấu *, ví dụ t*x^2. "
              "Cài thêm: pip install sympy)\n")
    while True:
        print("\n================ MENU ================")
        print(" 1) Bài toán biên PTVP cấp 2  (loại 1 / 2 / 3 / hỗn hợp)")
        print(" 2) Bài toán giá trị riêng")
        print(" 3) Phương trình truyền nhiệt u_t - a·u_xx = f(t,x)  (Câu 42...)")
        print(" 0) Thoát")
        c = ask("Chọn", "3")
        if c == "0":
            break
        if c not in ("1", "2", "3"):
            continue
        d = ask_int("Số chữ số thập phân khi in", 6, 2, 12)
        R = Report()
        try:
            {"1": module_ode, "2": module_eigen, "3": module_heat}[c](R, d)
        except KeyboardInterrupt:
            print("\n(Đã hủy)")
            continue
        except Exception as err:
            print(f"\n!!! Lỗi khi tính: {err}")
            continue
        path = R.save({"1": "loigiai_bai_toan_bien", "2": "loigiai_gia_tri_rieng",
                       "3": "loigiai_truyen_nhiet"}[c])
        print(f"\n>>> Lời giải đã lưu vào file: {os.path.abspath(path)}")


if __name__ == "__main__":
    main()
