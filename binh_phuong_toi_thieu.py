# -*- coding: utf-8 -*-
"""
BÌNH PHƯƠNG TỐI THIỂU - tìm hàm thực nghiệm, in ra lời giải như bài thi
=======================================================================
Cách chạy:   python binh_phuong_toi_thieu.py
Không cần cài thêm thư viện, không cần file nào khác. Đọc được .xlsx và .csv.

Làm được các dạng:
  1. y = a.phi1(x) + b.phi2(x) + ...   (hàm cơ sở tùy ý: x, x^2, 1/x, cos(x), ln(x), ...)
  2. y = a.e^(b.phi1(x) + c.phi2(x) + ...) + C
  3. y = a.x^b + C
  4. y = ln(a.phi1(x) + b.phi2(x) + ...)
  5. Viết thuật toán (câu hỏi lý thuyết)
"""
import ast
import csv
import glob
import math
import os
import re
import sys
import zipfile
import xml.etree.ElementTree as ET
from fractions import Fraction

# ======================================================================
# PHẦN 1. ĐỌC BIỂU THỨC HÀM CƠ SỞ
# ======================================================================
HAM = {"sin": math.sin, "cos": math.cos, "tan": math.tan, "exp": math.exp, "ln": math.log,
       "log": math.log10, "lg": math.log10, "sqrt": math.sqrt, "abs": abs, "arctan": math.atan,
       "atan": math.atan, "sinh": math.sinh, "cosh": math.cosh, "cot": lambda t: 1 / math.tan(t)}
HANG = {"pi": math.pi, "e": math.e}


class HamCoSo:
    """Một hàm cơ sở, tạo từ chuỗi như x^2, 1/x, cos(x), x*ln(x), e^x."""

    def __init__(self, s):
        goc = s
        s = s.strip().lower().translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")) \
            if not re.search("[⁰¹²³⁴⁵⁶⁷⁸⁹]", s) else \
            re.sub("[⁰¹²³⁴⁵⁶⁷⁸⁹]+", lambda m: "^" + m.group().translate(
                str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")), s.strip().lower())
        s = s.replace("√", "sqrt").replace("·", "*").replace("−", "-").replace("^", "**")
        ten = "|".join(sorted(HAM, key=len, reverse=True))
        # cosx, cos x, cos2x -> cos(...)
        s = re.sub(rf"({ten})\s*(\d*\.?\d*\s*\*?\s*x(?:\*\*\d+)?)", r"\1(\2)", s)
        s = re.sub(r"(\d)\s*(?=[a-z(])", r"\1*", s)
        s = re.sub(r"\)\s*(?=[a-z0-9(])", ")*", s)
        s = re.sub(rf"\bx\s*(?=\(|{ten}|e\b|pi\b)", "x*", s)
        s = re.sub(r"\bx\s+(?=x)", "x*", s)
        s = re.sub(r"\bpi\s*(?=[x(])", "pi*", s)
        try:
            cay = ast.parse(s.strip(), mode="eval").body
            self._kt(cay)
        except (SyntaxError, ValueError):
            raise ValueError(f"không hiểu hàm '{goc.strip()}'; ví dụ đúng: x^2, 1/x, cos(x), x*ln(x)")
        self.cay = cay
        t = re.sub(r"\s+", "", s)
        t = re.sub(r"\*\*(\d+)(?![\d.])", lambda m: mu(m.group(1)), t)
        t = re.sub(r"\*\*\((-?\d+)\)", lambda m: mu(m.group(1)), t)
        t = t.replace("**", "^").replace("*", "·")
        self.ten = re.sub(r"(?<=[^(/·^])([+-])", r" \1 ", t)

    def _kt(self, n):
        if isinstance(n, ast.BinOp) and isinstance(n.op, (ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow)):
            self._kt(n.left)
            self._kt(n.right)
        elif isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.USub, ast.UAdd)):
            self._kt(n.operand)
        elif isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in HAM and len(n.args) == 1:
            self._kt(n.args[0])
        elif isinstance(n, ast.Name) and (n.id == "x" or n.id in HANG):
            pass
        elif isinstance(n, ast.Constant) and isinstance(n.value, (int, float)):
            pass
        else:
            raise ValueError

    def _tinh(self, n, x):
        if isinstance(n, ast.BinOp):
            a, b = self._tinh(n.left, x), self._tinh(n.right, x)
            if isinstance(n.op, ast.Add):
                return a + b
            if isinstance(n.op, ast.Sub):
                return a - b
            if isinstance(n.op, ast.Mult):
                return a * b
            if isinstance(n.op, ast.Div):
                return a / b
            v = a ** b
            if isinstance(v, complex):
                raise ValueError
            return v
        if isinstance(n, ast.UnaryOp):
            v = self._tinh(n.operand, x)
            return -v if isinstance(n.op, ast.USub) else v
        if isinstance(n, ast.Call):
            return HAM[n.func.id](self._tinh(n.args[0], x))
        if isinstance(n, ast.Name):
            return x if n.id == "x" else HANG[n.id]
        return float(n.value)

    def __call__(self, x):
        try:
            return float(self._tinh(self.cay, float(x)))
        except (ValueError, ZeroDivisionError, OverflowError):
            raise ValueError(f"hàm {self.ten} không tính được tại x = {chinh_xac(Fraction(x))}")

    @property
    def la_hang(self):
        return not any(isinstance(n, ast.Name) and n.id == "x" for n in ast.walk(self.cay))

    @property
    def don(self):
        """True nếu viết liền được sau hệ số mà không cần ngoặc."""
        return not isinstance(self.cay, (ast.UnaryOp,)) and not (
            isinstance(self.cay, ast.BinOp) and isinstance(self.cay.op, (ast.Add, ast.Sub)))


# ======================================================================
# PHẦN 2. PHƯƠNG PHÁP BÌNH PHƯƠNG TỐI THIỂU
# ======================================================================


def khu_gauss(M, b):
    """Khử Gauss (chọn trụ). Trả về (ma trận tam giác, vế phải, nghiệm hoặc None)."""
    m = len(M)
    A, v = [list(r) for r in M], list(b)
    cheo = [abs(M[i][i]) for i in range(m)]
    for c in range(m):
        p = next((i for i in range(c, m) if abs(A[i][c]) > cheo[i] / 10 ** 13), None)
        if p is None:
            return A, v, None
        A[c], A[p], v[c], v[p], cheo[c], cheo[p] = A[p], A[c], v[p], v[c], cheo[p], cheo[c]
        for i in range(c + 1, m):
            t = A[i][c] / A[c][c]
            A[i] = [A[i][j] - t * A[c][j] for j in range(m)]
            v[i] -= t * v[c]
    z = [Fraction(0)] * m
    for i in range(m - 1, -1, -1):
        z[i] = (v[i] - sum(A[i][j] * z[j] for j in range(i + 1, m))) / A[i][i]
    return A, v, z


def binh_phuong_toi_thieu(P, Y, w=None):
    """P[i][j] = phi_j(x_i). Lập M = P^t W P, b = P^t W Y (cộng chính xác) và giải M.a = b."""
    m, F = len(P[0]), Fraction
    P = [[F(v) for v in r] for r in P]
    Y = [F(v) for v in Y]
    w = [F(1)] * len(P) if w is None else [F(v) for v in w]
    M = [[sum(wi * r[j] * r[k] for wi, r in zip(w, P)) for k in range(m)] for j in range(m)]
    b = [sum(wi * r[j] * yi for wi, r, yi in zip(w, P, Y)) for j in range(m)]
    T, v, z = khu_gauss(M, b)
    return dict(M=M, b=b, T=T, v=v, z=z)


class MoHinh:
    """Dạng hàm thực nghiệm.
    'tt': y = a.phi1 + b.phi2 + ...            'mu': y = a.e^(b.phi1 + c.phi2 + ...) + C
    'lt': y = a.x^b + C                        'ln': y = ln(a.phi1 + b.phi2 + ...) + C"""

    def __init__(self, loai, phi, C=Fraction(0)):
        self.loai, self.C = loai, C
        self.phi = [] if loai == "lt" else phi
        self.dau = 1

    # --- đưa về dạng tuyến tính
    @property
    def ts(self):
        """Tên các tham số."""
        n = {"tt": len(self.phi), "ln": len(self.phi), "mu": len(self.phi) + 1, "lt": 2}[self.loai]
        return list("abcdghkpqrs")[:n]

    @property
    def an(self):
        """Tên các ẩn của hệ tuyến tính."""
        return (["A"] + self.ts[1:]) if self.loai in ("mu", "lt") else self.ts

    @property
    def co_so(self):
        """Tên các hàm cơ sở của bài toán tuyến tính."""
        if self.loai == "mu":
            return ["1"] + [f.ten for f in self.phi]
        if self.loai == "lt":
            return ["1", "ln(x)"]
        return [f.ten for f in self.phi]

    def hang(self, x):
        if self.loai == "mu":
            return [1.0] + [f(x) for f in self.phi]
        if self.loai == "lt":
            if x <= 0:
                raise ValueError(f"dạng y = a·x^b cần mọi x > 0, nhưng có x = {chinh_xac(Fraction(x))}")
            return [1.0, math.log(x)]
        return [f(x) for f in self.phi]

    def bien_doi_y(self, y):
        u = [v - self.C for v in y]
        if self.loai == "tt":
            return u
        if self.loai == "ln":
            return [math.exp(v) for v in u]
        ten = "y" if self.C == 0 else f"y - ({chinh_xac(self.C)})"
        if all(v > 0 for v in u):
            self.dau = 1
        elif all(v < 0 for v in u):
            self.dau = -1
        else:
            raise ValueError(f"{ten} không cùng dấu trên toàn bộ dữ liệu nên không lấy ln được")
        return [math.log(self.dau * v) for v in u]

    def trong_so(self, y):
        """w_i để cực tiểu gần đúng sai lệch của chính y (delta(ln y) ~ delta y / y)."""
        u = [float(v - self.C) for v in y]
        return [math.exp(-2 * v) for v in u] if self.loai == "ln" else [v * v for v in u]

    def tham_so(self, z):
        return [self.dau * math.exp(z[0])] + [float(v) for v in z[1:]] if self.loai in ("mu", "lt") \
            else [float(v) for v in z]

    def g(self, z, x):
        t = math.fsum(float(a) * p for a, p in zip(z, self.hang(x)))
        if self.loai in ("mu", "lt"):
            t = self.dau * math.exp(t)
        elif self.loai == "ln":
            if t <= 0:
                raise ValueError(f"biểu thức trong ln không dương tại x = {chinh_xac(Fraction(x))}")
            t = math.log(t)
        return t + float(self.C)

    # --- viết công thức
    def tong(self, he_so, phi):
        """Viết tổng he_so[j]*phi[j]; he_so là chữ hoặc số."""
        s = ""
        for a, f in zip(he_so, phi):
            if isinstance(a, str):
                am, t = False, a
            else:
                am, t = a < 0, so(abs(a))
                if "·" in t and not (f.la_hang and f.ten == "1"):
                    t = f"({t})"
            if f.ten != "1":
                if f.ten.startswith("1/"):
                    t += f.ten[1:]
                else:
                    t += "·" + (f.ten if f.don else f"({f.ten})")
            s += (("-" if am else "") if not s else (" - " if am else " + ")) + t
        return s

    def viet(self, ts=None):
        ts = self.ts if ts is None else ts
        a = ts[0]
        chu = isinstance(a, str)
        if self.loai == "tt":
            s = self.tong(ts, self.phi)
        elif self.loai == "ln":
            s = f"ln({self.tong(ts, self.phi)})"
        else:
            s = a if chu else (("-" if a < 0 else "") + so(abs(a)))
            if self.loai == "mu":
                s += f"·e^({self.tong(ts[1:], self.phi)})"
            else:
                b = ts[1]
                s += "·x^b" if chu else f"·x^{so(b)}" if b >= 0 else f"·x^({so(b)})"
        if self.C:
            s += (" - " if self.C < 0 else " + ") + chinh_xac(abs(self.C))
        return s


def sai_so(mh, z, x, y):
    """(sigma, danh sách g(x_i)); None nếu không tính được."""
    try:
        g = [mh.g(z, v) for v in x]
        S = math.fsum((a - float(b)) ** 2 for a, b in zip(g, y))
        return dict(g=g, S=S, sigma=math.sqrt(S / len(x)))
    except (ValueError, OverflowError):
        return None


# ======================================================================
# PHẦN 3. ĐỊNH DẠNG SỐ, CÔNG THỨC, BẢNG
# ======================================================================
_TREN = str.maketrans("0123456789-+n", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺ⁿ")
_DUOI = str.maketrans("0123456789-+", "₀₁₂₃₄₅₆₇₈₉₋₊")
SO_LE = 7          # số chữ số thập phân khi in, chương trình sẽ hỏi lại
THU_MUC = os.path.dirname(os.path.abspath(__file__))


def mu(k):
    return str(k).translate(_TREN)


def chinh_xac(v):
    """In đúng giá trị đề cho, không làm tròn."""
    v = Fraction(v)
    for e in range(0, 16):
        if (v * 10 ** e).denominator == 1:
            return f"{_co_dinh(v, e)}"
    return f"{float(v):.10g}"


def _co_dinh(v, e):
    q = round(abs(v) * 10 ** e)
    s = str(q).rjust(e + 1, "0")
    s = s[:-e] + "." + s[-e:] if e else s
    return ("-" if v < 0 and q else "") + s


def so(v):
    """Làm tròn SO_LE chữ số; số quá nhỏ thì viết dạng a·10^b."""
    v = Fraction(v)
    if v == 0:
        return "0"
    if (v * 10 ** SO_LE).denominator == 1:
        s = _co_dinh(v, SO_LE)
        return s.rstrip("0").rstrip(".") if "." in s else s
    if abs(v) >= Fraction(1, 10 ** max(SO_LE - 4, 1)):
        return _co_dinh(v, SO_LE)
    m, e = f"{float(v):.5e}".split("e")
    return f"{m}·10{mu(int(e))}"


def bang(tieu_de, hang, cot_dau=1, rong=118):
    """Kẻ bảng. Bảng quá rộng thì tách thành nhiều phần."""
    hang = [["" if v is None else str(v) for v in r] for r in hang]
    w = [max(len(r[j]) for r in [tieu_de] + hang) + 2 for j in range(len(tieu_de))]
    dau = list(range(cot_dau))
    phan, cur, tong = [], [], sum(w[j] + 1 for j in dau)
    for j in range(cot_dau, len(tieu_de)):
        if cur and tong + sum(w[c] + 1 for c in cur) + w[j] > rong:
            phan.append(cur)
            cur = []
        cur.append(j)
    phan.append(cur)
    out = []
    for so_phan, p in enumerate(phan):
        cot = dau + p

        def ke(a, b, c):
            return a + b.join("─" * w[j] for j in cot) + c
        if so_phan:
            out.append("  (bảng tiếp theo)")
        out.append(ke("┌", "┬", "┐"))
        out.append("│" + "│".join(tieu_de[j].center(w[j]) for j in cot) + "│")
        out.append(ke("├", "┼", "┤"))
        for r in hang:
            if so_phan and not any(r[j] for j in p):
                continue        # bỏ hàng trống ở phần bảng tiếp theo
            out.append("│" + "│".join(r[j].rjust(w[j] - 1) + " " for j in cot) + "│")
        out.append(ke("└", "┴", "┘"))
    return "\n".join(out)


def bang_du_lieu(x, y, i0=0):
    if len(x) <= 10:
        td = ["i"] + [str(i0 + i) for i in range(len(x))]
        return bang(td, [["x"] + [chinh_xac(v) for v in x],
                         ["y"] + [chinh_xac(v) for v in y]])
    hien = list(range(4)) + [None] + list(range(len(x) - 3, len(x))) \
        if len(x) > 20 else list(range(len(x)))
    return bang(["i", "x", "y"],
                [["...", "...", "..."] if i is None else
                 [i0 + i, chinh_xac(x[i]), chinh_xac(y[i])] for i in hien])


class BaiLam:
    def __init__(self):
        self.dong = []

    def __call__(self, s=""):
        self.dong.append(s)
        print(s)

    def muc(self, s):
        self()
        self("═" * 78)
        self(s)
        self("═" * 78)

    def y(self, s):
        self()
        self("■ " + s)
        self()

    def luu(self, ten):
        ten = re.sub(r'[\\/:*?"<>|]+', "", ten).strip().replace(" ", "_") or "loi_giai"
        f = os.path.join(THU_MUC, f"{ten}.txt")
        i = 2
        while os.path.exists(f):
            f = os.path.join(THU_MUC, f"{ten}_{i}.txt")
            i += 1
        with open(f, "w", encoding="utf-8-sig") as fp:
            fp.write("\n".join(self.dong) + "\n")
        return os.path.abspath(f)


# ======================================================================
# PHẦN 4. THUẬT TOÁN (viết vào bài thi)
# ======================================================================
TT_TQ = """\
THUẬT TOÁN: XÁC ĐỊNH HÀM THỰC NGHIỆM BẰNG PHƯƠNG PHÁP BÌNH PHƯƠNG TỐI THIỂU

Input : n điểm (xᵢ, yᵢ), i = 1, ..., n;  hệ hàm cơ sở φ₁(x), ..., φₘ(x), m ≤ n.
Output: g(x) = a₁φ₁(x) + a₂φ₂(x) + ... + aₘφₘ(x) và sai số trung bình phương σ.

Bước 1. Lập ma trận Φ cỡ n × m:   Φ[i][j] := φⱼ(xᵢ),   i = 1, ..., n;  j = 1, ..., m.
        Lập vectơ y := (y₁, y₂, ..., yₙ)ᵗ.
Bước 2. Tính ma trận M = ΦᵗΦ cỡ m × m và vectơ b = Φᵗy:
          M[j][k] := Σᵢ φⱼ(xᵢ)·φₖ(xᵢ),    j, k = 1, ..., m
          b[j]    := Σᵢ φⱼ(xᵢ)·yᵢ,        j = 1, ..., m
Bước 3. Giải hệ phương trình tuyến tính M·a = b (khử Gauss), được a = (a₁, ..., aₘ)ᵗ.
        Nếu M suy biến thì kết luận: hệ hàm cơ sở phụ thuộc tuyến tính trên lưới điểm.
Bước 4. Tính sai số trung bình phương:
          S := 0
          với i = 1, ..., n:
            gᵢ := a₁φ₁(xᵢ) + ... + aₘφₘ(xᵢ);     S := S + (gᵢ - yᵢ)²
          σ := √(S/n)
Bước 5. Xuất g(x) = a₁φ₁(x) + ... + aₘφₘ(x) và σ."""

TT_MU = """\
THUẬT TOÁN: XÁC ĐỊNH HÀM THỰC NGHIỆM DẠNG y = a·e^(b₁φ₁(x) + b₂φ₂(x))

Ý tưởng: lấy ln hai vế để đưa về dạng tuyến tính theo tham số.
  yᵢ > 0 với mọi i:   ln y = ln a + b₁φ₁(x) + b₂φ₂(x)
  yᵢ < 0 với mọi i:   ln(-y) = ln(-a) + b₁φ₁(x) + b₂φ₂(x)
(φ₁, φ₂ không phải hàm hằng, vì hằng số trên mũ đã nằm trong a: a·e^c = hằng số.)

Input : n điểm (xᵢ, yᵢ), i = 1, ..., n;  các hàm φ₁(x), φ₂(x).
Output: a, b₁, b₂ và sai số trung bình phương σ.

Bước 1. Xét dấu:  nếu yᵢ > 0 với mọi i thì s := 1;
                  nếu yᵢ < 0 với mọi i thì s := -1;
                  ngược lại thì dừng, dữ liệu không phù hợp với dạng hàm này.
Bước 2. Đổi biến:  Yᵢ := ln(s·yᵢ),  i = 1, ..., n;   A = ln(s·a).
        Bài toán trở thành Y = A·1 + b₁φ₁(x) + b₂φ₂(x), hệ cơ sở {1, φ₁, φ₂}.
Bước 3. Lập Φ = [1  φ₁  φ₂] cỡ n × 3;   hệ (ΦᵗΦ)·(A, b₁, b₂)ᵗ = ΦᵗY là:
          n·A        + b₁·Σφ₁(xᵢ)        + b₂·Σφ₂(xᵢ)        = ΣYᵢ
          A·Σφ₁(xᵢ)  + b₁·Σφ₁(xᵢ)²       + b₂·Σφ₁(xᵢ)φ₂(xᵢ)  = Σφ₁(xᵢ)Yᵢ
          A·Σφ₂(xᵢ)  + b₁·Σφ₁(xᵢ)φ₂(xᵢ)  + b₂·Σφ₂(xᵢ)²       = Σφ₂(xᵢ)Yᵢ
Bước 4. Giải hệ được A, b₁, b₂.   Tính a := s·e^A.
Bước 5. Tính gᵢ := a·e^(b₁φ₁(xᵢ) + b₂φ₂(xᵢ));    σ := √[(1/n)·Σ(gᵢ - yᵢ)²].
Bước 6. Xuất y = a·e^(b₁φ₁(x) + b₂φ₂(x)) và σ."""

TT_LT = """\
THUẬT TOÁN: XÁC ĐỊNH HÀM THỰC NGHIỆM DẠNG y = a·x^b

Ý tưởng: với x > 0, lấy ln hai vế:
  yᵢ > 0 với mọi i:   ln y = ln a + b·ln x
  yᵢ < 0 với mọi i:   ln(-y) = ln(-a) + b·ln x

Input : n điểm (xᵢ, yᵢ), xᵢ > 0, i = 1, ..., n.
Output: a, b và sai số trung bình phương σ.

Bước 1. Kiểm tra xᵢ > 0 với mọi i. Xét dấu:
          nếu yᵢ > 0 với mọi i thì s := 1;   nếu yᵢ < 0 với mọi i thì s := -1;
          ngược lại thì dừng, dữ liệu không phù hợp với dạng hàm này.
Bước 2. Đổi biến:  Xᵢ := ln xᵢ;   Yᵢ := ln(s·yᵢ);   A = ln(s·a).
        Bài toán trở thành hàm bậc nhất Y = A + b·X.
Bước 3. Lập hệ phương trình:
          n·A    + b·ΣXᵢ   = ΣYᵢ
          A·ΣXᵢ  + b·ΣXᵢ²  = ΣXᵢYᵢ
Bước 4. Giải hệ:
          b := (n·ΣXᵢYᵢ - ΣXᵢ·ΣYᵢ) / (n·ΣXᵢ² - (ΣXᵢ)²)
          A := (ΣYᵢ - b·ΣXᵢ)/n;      a := s·e^A
Bước 5. Tính gᵢ := a·xᵢ^b;    σ := √[(1/n)·Σ(gᵢ - yᵢ)²].
Bước 6. Xuất y = a·x^b và σ."""

TT_LN = """\
THUẬT TOÁN: XÁC ĐỊNH HÀM THỰC NGHIỆM DẠNG y = ln(b₁φ₁(x) + ... + bₘφₘ(x))

Ý tưởng: lấy mũ hai vế:  e^y = b₁φ₁(x) + ... + bₘφₘ(x), tuyến tính theo tham số.

Input : n điểm (xᵢ, yᵢ), i = 1, ..., n;  các hàm φ₁(x), ..., φₘ(x).
Output: b₁, ..., bₘ và sai số trung bình phương σ.

Bước 1. Đổi biến:  Yᵢ := e^(yᵢ),  i = 1, ..., n.
Bước 2. Lập Φ[i][j] := φⱼ(xᵢ);   M := ΦᵗΦ;   d := ΦᵗY.
Bước 3. Giải hệ M·(b₁, ..., bₘ)ᵗ = d.
Bước 4. Tính uᵢ := b₁φ₁(xᵢ) + ... + bₘφₘ(xᵢ). Nếu có uᵢ ≤ 0 thì dạng hàm không phù hợp.
        gᵢ := ln(uᵢ);    σ := √[(1/n)·Σ(gᵢ - yᵢ)²].
Bước 5. Xuất y = ln(b₁φ₁(x) + ... + bₘφₘ(x)) và σ."""

THUAT_TOAN = {"tt": TT_TQ, "mu": TT_MU, "lt": TT_LT, "ln": TT_LN}


def in_van_ban(o, ds):
    for i, t in enumerate(ds):
        if i:
            o()
            o("─" * 78)
        o()
        o("\n".join("  " + d if d else "" for d in t.split("\n")))


# ======================================================================
# PHẦN 5. TRÌNH BÀY LỜI GIẢI
# ======================================================================


def luy_thua(t):
    """Số mũ nếu t là lũy thừa của x (1, x, x², 1/x, 1/x²), ngược lại None."""
    if t == "1":
        return 0
    m = re.fullmatch(r"(1/)?x([⁰¹²³⁴⁵⁶⁷⁸⁹]*)", t)
    if not m:
        return None
    k = int(m.group(2).translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")) or 1)
    return -k if m.group(1) else k


def tich_phi(p, q):
    """Viết tích hai hàm cơ sở, ví dụ x²·cos(x). Lũy thừa của x thì cộng số mũ."""
    k1, k2 = luy_thua(p), luy_thua(q)
    if k1 is not None and k2 is not None:
        k = k1 + k2
        t = "1" if k == 0 else "x" if abs(k) == 1 else "x" + mu(abs(k))
        return t if k >= 0 else f"(1/{t})"
    def ng(t):
        return f"({t})" if re.search(r" [+-] |/|^-", t) else t
    if p == "1":
        return ng(q)
    if q == "1":
        return ng(p)
    if p == q:
        return f"[{p}]²"
    return ng(p) + "·" + ng(q)


def in_cong_thuc(o, mh):
    """Xây dựng hệ phương trình cho đúng dạng hàm của bài."""
    an, cs_ = mh.an, mh.co_so
    Y = "y" if mh.loai == "tt" and not mh.C else "Y"
    m = len(an)
    o()
    if mh.loai != "tt" or mh.C:
        o("  1) Đưa về dạng tuyến tính theo tham số.")
        y_ = "y" if not mh.C else f"y {'+' if mh.C < 0 else '-'} {chinh_xac(abs(mh.C))}"
        if mh.C:
            o(f"     Chuyển hằng số sang vế trái: đặt y' = {y_}.")
            y_ = "y'"
        if mh.loai == "tt":
            o(f"     Y = y' = {mh.tong(mh.ts, mh.phi)}")
        elif mh.loai == "ln":
            o(f"     Lấy mũ hai vế, đặt Y = e^{y_}:   Y = {mh.tong(mh.ts, mh.phi)}")
        else:
            du, a_ = (("", "a") if mh.dau > 0 else ("-", "-a"))
            if mh.dau < 0:
                o(f"     Vì {y_} < 0 tại mọi điểm nên a < 0, lấy ln của -{y_}:")
            else:
                o(f"     Vì {y_} > 0 tại mọi điểm nên a > 0, lấy ln hai vế:")
            vp = mh.tong(mh.ts[1:], mh.phi) if mh.loai == "mu" else "b·ln(x)"
            o(f"        ln({du}{y_}) = ln({a_}) + {vp}")
            o(f"     Đặt Y = ln({du}{y_}), A = ln({a_}) thì   Y = A + {vp}")
        o("  2) Tổng bình phương sai lệch:")
    else:
        o("  1) Tổng bình phương sai lệch:")
    ts = " + ".join(a + ("" if c == "1" else "·" + (f"({c})" if re.search(r" [+-] |/|^-", c) else c))
                    for a, c in zip(an, cs_))
    o(f"        S({', '.join(an)}) = Σ [{ts} - {Y}]² → min      (Σ lấy theo i = 1, ..., n)")
    o(f"  {3 if (mh.loai != 'tt' or mh.C) else 2}) S đạt cực tiểu tại điểm dừng: "
      + ", ".join(f"∂S/∂{a} = 0" for a in an) + ", tức là")
    o()
    dong = []
    for j in range(m):
        v = []
        for k in range(m):
            t = tich_phi(cs_[min(j, k)], cs_[max(j, k)])
            v.append(f"{an[k]}·" + ("n" if t == "1" else "Σ" + t))
        dong.append(v + ["Σ" + (Y if cs_[j] == "1" else tich_phi(cs_[j], Y))])
    w = [max(len(r[k]) for r in dong) for k in range(m)]
    for r in dong:
        o("        " + " + ".join(r[k].ljust(w[k]) for k in range(m)) + " = " + r[m])
    o()
    o(f"     Dạng ma trận: (ΦᵗΦ)·({', '.join(an)})ᵗ = Φᵗ{Y},  với Φ = [{'  '.join(cs_)}].")
    if mh.loai in ("mu", "lt"):
        o(f"     Giải được A thì a = {'-' if mh.dau < 0 else ''}e^A.")


def rut_gon(n, dau=6, cuoi=4):
    return list(range(n)) if n <= 20 else list(range(dau)) + [None] + list(range(n - cuoi, n))


def in_bang_phi(o, x, y, P, Y, mh):
    n = len(x)
    td = ["i", "xᵢ", "yᵢ"]
    doi = mh.loai != "tt" or mh.C != 0
    if doi:
        td.append("Yᵢ")
    cot = [(j, c) for j, c in enumerate(mh.co_so) if c not in ("1", "x")]
    td += [c for _, c in cot]
    hang = []
    for i in rut_gon(n):
        if i is None:
            hang.append(["..."] * len(td))
            continue
        r = [i + 1, chinh_xac(x[i]), chinh_xac(y[i])] + ([so(Y[i])] if doi else [])
        hang.append(r + [so(P[i][j]) for j, _ in cot])
    o(bang(td, hang, cot_dau=3))
    if n > 20:
        o(f"  (Bảng có {n} điểm, chỉ ghi các dòng đầu và cuối; các tổng dưới đây tính trên cả {n} điểm.)")


def in_he(o, mh, r):
    an, m = mh.an, len(mh.an)
    o(bang(an + ["vế phải"], [[so(v) for v in r["M"][j]] + [so(r["b"][j])] for j in range(m)], cot_dau=0))


def in_giai(o, mh, r):
    an, m = mh.an, len(mh.an)
    o("  Khử Gauss đưa về hệ tam giác trên:")
    o()
    o(bang(an + ["vế phải"], [[so(v) for v in r["T"][j]] + [so(r["v"][j])] for j in range(m)], cot_dau=0))
    o()
    o("  Thế ngược từ dưới lên:   " + ";   ".join(f"{a} = {so(v)}" for a, v in zip(an, r["z"])))
    if mh.loai in ("mu", "lt"):
        d = "-" if mh.dau < 0 else ""
        o(f"  Suy ra  a = {d}e^A = {d}e^({so(r['z'][0])}) = {so(mh.tham_so(r['z'])[0])}")


def in_sai_so(o, x, y, e):
    n = len(x)
    hang = []
    for i in rut_gon(n):
        if i is None:
            hang.append(["..."] * 6)
            continue
        d = e["g"][i] - float(y[i])
        hang.append([i + 1, chinh_xac(x[i]), chinh_xac(y[i]), so(e["g"][i]), so(d), so(d * d)])
    o(bang(["i", "xᵢ", "yᵢ", "g(xᵢ)", "g(xᵢ) - yᵢ", "(g(xᵢ) - yᵢ)²"], hang))
    o()
    o(f"  S = Σ(g(xᵢ) - yᵢ)² = {so(e['S'])}")
    o(f"  σ = √(S/n) = √({so(e['S'])}/{n}) = {so(e['sigma'])}")


def giai(o, ten, mh, x, y, ds_xs, co_tt):
    n = len(x)
    Y = mh.bien_doi_y(y)
    P = [mh.hang(float(v)) for v in x]
    r = binh_phuong_toi_thieu(P, Y)
    doi = mh.loai != "tt"
    o("═" * 78)
    o(f"{ten.upper()}: HÀM THỰC NGHIỆM BẰNG PHƯƠNG PHÁP BÌNH PHƯƠNG TỐI THIỂU")
    o("═" * 78)
    o()
    o(f"Cho bảng dữ liệu gồm n = {n} điểm:")
    o()
    if n <= 10:
        o(bang_du_lieu(x, y, 1))
    else:
        o(bang(["i", "xᵢ", "yᵢ"], [["..."] * 3 if i is None else
                                   [i + 1, chinh_xac(x[i]), chinh_xac(y[i])] for i in rut_gon(n)]))
    o()
    o(f"Yêu cầu: xác định hàm thực nghiệm dạng  y = {mh.viet()}")
    o.muc("I. KÍ HIỆU")
    o()
    o("  (xᵢ, yᵢ), i = 1, ..., n : dữ liệu;   n : số điểm")
    o(f"  g(x) = {mh.viet()} : hàm thực nghiệm cần tìm;   {', '.join(mh.ts)} : các tham số")
    o("  φⱼ(x) : các hàm cơ sở của bài toán tuyến tính, ở đây là  " + ",  ".join(mh.co_so))
    o("  Φ = [φⱼ(xᵢ)] : ma trận giá trị hàm cơ sở, n hàng;   Φᵗ : ma trận chuyển vị")
    if doi:
        o("  Y : biến mới sau khi đưa về dạng tuyến tính" + (";   A = ln|a|" if mh.loai in ("mu", "lt") else ""))
    o("  S : tổng bình phương sai lệch;   σ = √(S/n) : sai số trung bình phương")
    o.muc("II. XÂY DỰNG CÔNG THỨC XÁC ĐỊNH THAM SỐ")
    in_cong_thuc(o, mh)
    muc = "III"
    if co_tt:
        o.muc("III. THUẬT TOÁN")
        in_van_ban(o, [THUAT_TOAN[mh.loai]])
        muc = "IV"
    o.muc(f"{muc}. LỜI GIẢI CHI TIẾT")
    b = 1
    o.y(f"Bước {b}. " + ("Đổi biến và tính" if doi or mh.C else "Tính") + " giá trị các hàm cơ sở")
    in_bang_phi(o, x, y, P, Y, mh)
    b += 1
    o.y(f"Bước {b}. Lập hệ phương trình (ΦᵗΦ)·({', '.join(mh.an)})ᵗ = Φᵗ{'Y' if doi or mh.C else 'y'}")
    in_he(o, mh, r)
    b += 1
    o.y(f"Bước {b}. Giải hệ")
    if r["z"] is None:
        o("  Hệ SUY BIẾN: các hàm cơ sở phụ thuộc tuyến tính trên lưới điểm (hoặc quá ít điểm khác nhau),")
        o("  không xác định được duy nhất các tham số. Cần bỏ bớt hàm cơ sở.")
        return None
    in_giai(o, mh, r)
    o()
    o(f"  Hàm thực nghiệm:  g(x) = {mh.viet(mh.tham_so(r['z']))}")
    b += 1
    o.y(f"Bước {b}. Tính sai số trung bình phương")
    e = sai_so(mh, r["z"], x, y)
    if e is None:
        o("  Không tính được g(x) tại một số điểm dữ liệu (giá trị không xác định hoặc quá lớn),")
        o("  dạng hàm này không phù hợp với dữ liệu.")
    else:
        in_sai_so(o, x, y, e)
    b += 1
    hc = None
    if doi:
        r2 = binh_phuong_toi_thieu(P, Y, mh.trong_so(y))
        e2 = sai_so(mh, r2["z"], x, y) if r2["z"] is not None else None
        if e2 and (e is None or e2["sigma"] < e["sigma"] / 2):
            hc = (r2, e2)
            in_hieu_chinh(o, mh, x, y, e, r2, e2, b)
            b += 1
    ds = [(mh, r, e, "")] + ([(mh, hc[0], hc[1], " (có hiệu chỉnh)")] if hc else [])
    gt = []
    for xs in ds_xs:
        o.y(f"Bước {b}. Tính gần đúng giá trị tại x* = {chinh_xac(xs)}")
        b += 1
        for _, q, _, nhan in ds:
            try:
                v = mh.g(q["z"], float(xs))
                o(f"  g({chinh_xac(xs)}) = {so(v)}{nhan}")
                gt.append((xs, v, nhan))
            except (ValueError, OverflowError):
                o(f"  Không tính được g({chinh_xac(xs)}){nhan}.")
        if not min(x) <= xs <= max(x):
            o("  Lưu ý: x* nằm ngoài khoảng dữ liệu nên giá trị này kém tin cậy.")
    o.muc("KẾT LUẬN")
    o()
    if hc:
        o("  Lấy biến đổi " + ("ln" if mh.loai != "ln" else "mũ") + " rồi áp dụng bình phương tối thiểu:")
    o(f"  y = {mh.viet(mh.tham_so(r['z']))}")
    o("  " + ("Sai số trung bình phương σ " + f"≈ {so(e['sigma'])}" if e else "Không tính được sai số."))
    if hc:
        o()
        o("  Có hiệu chỉnh trọng số (nên dùng vì sai số nhỏ hơn nhiều):")
        o(f"  y = {mh.viet(mh.tham_so(hc[0]['z']))}")
        o(f"  Sai số trung bình phương σ ≈ {so(hc[1]['sigma'])}")
    if gt:
        o()
        for xs, v, nhan in gt:
            o(f"  y({chinh_xac(xs)}) ≈ {so(v)}{nhan}")
    o()
    o("  (Máy tính giữ đủ chữ số khi tính, chỉ làm tròn khi viết ra.)")
    return dict(r=r, e=e, hc=hc)


def in_hieu_chinh(o, mh, x, y, e, r2, e2, b):
    o.y(f"Bước {b}. Nhận xét và hiệu chỉnh")
    if e:
        o(f"  Sai số σ = {so(e['sigma'])} lớn so với dữ liệu (|y| lớn nhất là {chinh_xac(max(abs(v) for v in y))}).")
    y_ = "y" if not mh.C else "y'"
    if mh.loai == "ln":
        o("  Nguyên nhân: Bước 3 làm nhỏ sai lệch của Y = e^y, không phải của y; các điểm có y lớn")
        o("  chi phối kết quả. Vì ΔY ≈ e^y·Δy nên lấy trọng số wᵢ = e^(-2yᵢ).")
    else:
        o(f"  Nguyên nhân: Bước 3 làm nhỏ sai lệch của Y = ln|{y_}|, không phải của y. Vì ΔY ≈ Δ{y_}/{y_}, các")
        o(f"  điểm có |{y_}| rất nhỏ (chủ yếu là sai số đo) bị phóng đại và chi phối kết quả.")
        o(f"  Khắc phục: nhân mỗi điểm với trọng số wᵢ = {y_}ᵢ², khi đó wᵢ(ΔYᵢ)² ≈ (Δ{y_}ᵢ)²:")
    o(f"      Σ wᵢ·[Y(xᵢ) - Yᵢ]² → min   ⇒   (ΦᵗWΦ)·{'(' + ', '.join(mh.an) + ')ᵗ'} = ΦᵗWY,  "
      "W = diag(w₁, ..., wₙ)")
    o()
    in_he(o, mh, r2)
    o()
    in_giai(o, mh, r2)
    o()
    o(f"  Hàm thực nghiệm sau hiệu chỉnh:  g(x) = {mh.viet(mh.tham_so(r2['z']))}")
    o()
    in_sai_so(o, x, y, e2)


# ======================================================================
# PHẦN 6. ĐỌC DỮ LIỆU VÀ MENU
# ======================================================================


class Thoat(Exception):
    pass


def thanh_so(s):
    s = str(s).strip().replace("−", "-").replace("–", "-")
    if "," in s and "." not in s:
        s = s.replace(",", ".")
    return Fraction(s)


def tach_so(s):
    """Tách dãy số. Cách nhau bởi dấu cách, tab hoặc ; . Nhận cả 1,2 và 1.2"""
    s = s.replace(";", " ").replace("|", " ").strip()
    tu = s.split()
    out = []
    for t in tu:
        t = t.strip(",")
        if not t:
            continue
        if "," in t and ("." in t or t.count(",") > 1):
            out += [thanh_so(u) for u in t.split(",") if u]
        else:
            out.append(thanh_so(t))
    return out


def hoi(cau, mac_dinh=None, doi=lambda s: s):
    while True:
        try:
            s = input(cau).strip()
        except EOFError:
            raise Thoat
        if not s and mac_dinh is not None:
            return mac_dinh
        try:
            if not s:
                raise ValueError("chưa nhập gì")
            return doi(s)
        except (ValueError, ZeroDivisionError) as e:
            tb = str(e)
            print("   >> Chưa đúng, nhập lại" + (" (cần nhập số nguyên)" if "int()" in tb else
                  " (cần nhập số)" if "Fraction" in tb else f" ({tb})") + ".")


def chon(cau, lua_chon, mac_dinh):
    def doi(s):
        if s not in lua_chon:
            raise ValueError("chỉ nhập " + ", ".join(lua_chon))
        return s
    return hoi(cau, mac_dinh, doi)


def cot_so(ten):
    v = 0
    for c in ten:
        v = v * 26 + ord(c) - 64
    return v - 1


def ten_cot(j):
    s, j = "", j + 1
    while j:
        j, r = divmod(j - 1, 26)
        s = chr(65 + r) + s
    return s


def doc_xlsx(f):
    """Đọc .xlsx bằng thư viện chuẩn. Trả về {tên sheet: (các ô số, các ô chữ)}."""
    M = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
    kq = {}
    with zipfile.ZipFile(f) as z:
        chuoi = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(M + "si"):
                chuoi.append("".join(t.text or "" for t in si.iter(M + "t")))
        lk = {r.get("Id"): r.get("Target")
              for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        for sh in ET.fromstring(z.read("xl/workbook.xml")).iter(M + "sheet"):
            dich = lk[sh.get(R)]
            duong = dich.lstrip("/") if dich.startswith("/") else "xl/" + dich
            if "worksheets" not in duong:
                continue
            o, van_ban = {}, {}
            for c in ET.fromstring(z.read(duong)).iter(M + "c"):
                v = c.find(M + "v")
                loai = c.get("t", "n")
                if loai == "inlineStr":
                    chu = "".join(t.text or "" for t in c.iter(M + "t"))
                elif v is None or v.text is None or loai in ("b", "e"):
                    continue
                else:
                    chu = chuoi[int(v.text)] if loai == "s" else v.text
                m = re.match(r"([A-Z]+)(\d+)", c.get("r"))
                try:
                    if loai == "n":
                        gt = Fraction(format(float(chu), ".13g"))
                    else:
                        gt = thanh_so(chu)
                except (ValueError, ZeroDivisionError):
                    van_ban[(int(m.group(2)) - 1, cot_so(m.group(1)))] = chu.strip()
                    continue
                o[(int(m.group(2)) - 1, cot_so(m.group(1)))] = gt
            kq[sh.get("name")] = (o, van_ban)
    return kq


def doc_csv(f):
    for enc in ("utf-8-sig", "utf-16", "cp1258"):
        try:
            with open(f, encoding=enc, newline="") as fp:
                nd = fp.read()
            break
        except UnicodeError:
            continue
    ngan = ";" if nd.count(";") >= nd.count("\n") / 2 and ";" in nd else "\t" if "\t" in nd else ","
    o = {}
    for i, r in enumerate(csv.reader(nd.splitlines(), delimiter=ngan)):
        for j, v in enumerate(r):
            try:
                o[(i, j)] = thanh_so(v)
            except (ValueError, ZeroDivisionError):
                pass
    return {"csv": o}


def cap_doc(o, c1, c2):
    ds = sorted(i for (i, j) in o if j == c1 and (i, c2) in o)
    return [(o[i, c1], o[i, c2]) for i in ds], ds


def cap_ngang(o, r1, r2):
    ds = sorted(j for (i, j) in o if i == r1 and (r2, j) in o)
    return [(o[r1, j], o[r2, j]) for j in ds], ds


def tim_file():
    """Tìm file dữ liệu ở thư mục chứa binh_phuong_toi_thieu.py, thư mục đang chạy và Downloads."""
    ds, da_co = [], set()
    nha = os.path.expanduser("~")
    for tm in (THU_MUC, os.getcwd(), os.path.join(nha, "Downloads"),
               os.path.join(nha, "OneDrive", "Downloads")):
        tm = os.path.realpath(tm)
        if tm in da_co or not os.path.isdir(tm):
            continue
        da_co.add(tm)
        co = [f for d in ("*.xlsx", "*.csv") for f in glob.glob(os.path.join(glob.escape(tm), d))
              if not os.path.basename(f).startswith("~$")]
        co.sort(key=os.path.getmtime, reverse=True)      # file mới nhất lên đầu
        ds += co[:10]
    return ds


def nhap_so_le(y):
    global SO_LE
    le = 0
    for v in y:
        while le < 12 and (v * 10 ** le).denominator != 1:
            le += 1
    md = max(7, min(le, 12))

    def doi(s):
        v = int(s)
        if not 3 <= v <= 14:
            raise ValueError("từ 3 đến 14")
        return v
    SO_LE = hoi(f"   Số chữ số sau dấu phẩy khi in (Enter = {md}): ", md, doi)


def co_khong(cau, mac_dinh="c"):
    return chon(cau + (" (c/k, Enter = có): " if mac_dinh == "c" else " (c/k, Enter = không): "),
                ["c", "k", "C", "K"], mac_dinh).lower() == "c"


def tim_khoi(o, chu):
    """Tìm các bảng (x, y) nằm trong một sheet. Trả về [(nhãn, mô tả, cặp số)]."""
    cot = sorted({j for _, j in o})
    doc, bo = [], -1
    for c in cot:
        if c <= bo:
            continue
        cap, vt = cap_doc(o, c, c + 1)
        if len(cap) < 3:
            continue
        # bỏ cột số thứ tự 1, 2, 3, ... nếu bên cạnh còn hai cột số nữa
        if all(cap[i + 1][0] - cap[i][0] == 1 for i in range(len(cap) - 1)) and cap[0][0] in (0, 1) \
                and len(cap_doc(o, c + 1, c + 2)[0]) >= 3:
            continue
        nhan = [chu[i, j] for i in range(vt[0] + 1) for j in (c - 1, c, c + 1)
                if (i, j) in chu and len(chu[i, j]) > 2]
        doc.append((nhan[-1] if nhan else "", f"cột {ten_cot(c)}, {ten_cot(c + 1)}, "
                    f"hàng {vt[0] + 1} đến {vt[-1] + 1}", cap))
        bo = c + 1
    ngang, bo = [], -1
    for r in sorted({i for i, _ in o}):
        if r <= bo:
            continue
        cap, vt = cap_ngang(o, r, r + 1)
        if len(cap) >= 3:
            ngang.append(("", f"hàng {r + 1}, {r + 2}, cột {ten_cot(vt[0])} đến {ten_cot(vt[-1])}", cap))
            bo = r + 1
    lon = [max((len(v[2]) for v in t), default=0) for t in (doc, ngang)]
    return doc if lon[0] >= lon[1] else ngang


def nhap_file():
    ds = tim_file()
    if ds:
        print("\n   Các file dữ liệu tìm thấy (mỗi thư mục, file mới nhất ở trên):")
        for i, f in enumerate(ds, 1):
            print(f"     {i}. {os.path.basename(f)}    [{os.path.basename(os.path.dirname(f))}]")
    else:
        print("\n   Không thấy file .xlsx hay .csv nào cạnh binh_phuong_toi_thieu.py hoặc trong Downloads.")
    print("   Nhập số thứ tự ở trên, hoặc kéo thả file (dán đường dẫn) vào đây rồi Enter.")

    def mo(s):
        s = s.strip().lstrip("&").strip().strip("'\"")
        if s.isdigit() and 1 <= int(s) <= len(ds):
            s = ds[int(s) - 1]
        if not os.path.exists(s) and os.path.exists(s.replace("\\ ", " ")):
            s = s.replace("\\ ", " ")
        if not os.path.isfile(s):
            raise ValueError("không tìm thấy file")
        if s.lower().endswith(".xls"):
            raise ValueError("file .xls cũ: mở bằng Excel, Save As thành .xlsx")
        try:
            tep = {t: (o, {}) for t, o in doc_csv(s).items()} if s.lower().endswith((".csv", ".txt")) \
                else doc_xlsx(s)
        except (zipfile.BadZipFile, KeyError, ET.ParseError):
            raise ValueError("không đọc được file, hãy Save As lại thành .xlsx")
        kh = [(t,) + k for t, (o, chu) in tep.items() for k in tim_khoi(o, chu)]
        if not kh:
            raise ValueError("file không có bảng x, y nào (hai cột hoặc hai hàng số nằm cạnh nhau)")
        return tep, kh
    tep, kh = hoi("   File: ", None, mo)
    print("\n   Các bảng (x, y) tìm thấy trong file:")
    for i, (t, nhan, mt, cap) in enumerate(kh, 1):
        print(f"     {i}. {nhan + ': ' if nhan else ''}{mt}, {len(cap)} điểm, bắt đầu "
              f"({chinh_xac(cap[0][0])}; {chinh_xac(cap[0][1])})   [sheet {t}]")

    def doi(s):
        if s.isdigit():
            if not 1 <= int(s) <= len(kh):
                raise ValueError(f"từ 1 đến {len(kh)}")
            return kh[int(s) - 1][3]
        t = s.upper().replace(",", " ").split()
        if len(t) == 2 and all(u.isalpha() for u in t):
            cap = cap_doc(tep[kh[0][0]][0], cot_so(t[0]), cot_so(t[1]))[0]
            if len(cap) >= 2:
                return cap
        raise ValueError("nhập số thứ tự, hoặc tên 2 cột, ví dụ: B C")
    cap = hoi("   Chọn bảng (Enter = 1; hoặc gõ tên cột x và cột y, vd: B C): ", kh[0][3], doi)
    return [a for a, _ in cap], [b for _, b in cap]


def nhap_tay():
    print("\n   Nhập các số cách nhau bởi dấu cách, ví dụ: 1.2 1.5 1.7")
    while True:
        x = hoi("   x: ", None, tach_so)
        y = hoi("   y: ", None, tach_so)
        if len(x) != len(y):
            print(f"   >> x có {len(x)} số nhưng y có {len(y)} số. Nhập lại.")
        elif len(x) < 2:
            print("   >> Cần ít nhất 2 điểm. Nhập lại.")
        else:
            return x, y


def tach_ham(s):
    """Tách danh sách hàm cơ sở, ngăn cách bởi dấu ; hoặc dấu phẩy ngoài ngoặc."""
    ds, sau, cur = [], 0, ""
    for c in s:
        sau += (c == "(") - (c == ")")
        if c in ";," and sau == 0:
            ds.append(cur)
            cur = ""
        else:
            cur += c
    ds.append(cur)
    ds = [HamCoSo(t) for t in ds if t.strip()]
    if not ds:
        raise ValueError("chưa nhập hàm nào")
    if len(ds) > 8:
        raise ValueError("tối đa 8 hàm")
    if len({f.ten for f in ds}) != len(ds):
        raise ValueError("có hàm bị nhập hai lần")
    return ds


def nhap_mo_hinh():
    print("\n   Dạng hàm thực nghiệm:")
    print("     1. Tổng các hàm:   y = a·φ₁(x) + b·φ₂(x) + ...      vd: y = ax + b/x,  y = ax² + b·cos x + c")
    print("     2. Dạng mũ:        y = a·e^(b·φ₁(x) + c·φ₂(x))      vd: y = a·e^(bx + cx²),  y = a·e^(bx) - 2")
    print("     3. Dạng lũy thừa:  y = a·x^b")
    print("     4. Dạng logarit:   y = ln(a·φ₁(x) + b·φ₂(x) + ...)")
    c = chon("   Chọn (Enter = 1): ", ["1", "2", "3", "4"], "1")
    loai = {"1": "tt", "2": "mu", "3": "lt", "4": "ln"}[c]
    phi = []
    if loai != "lt":
        if loai == "mu":
            print("\n   Nhập các hàm φ trên mũ (không kèm a, b, c), cách nhau bởi dấu ;")
            print("   Ví dụ: y = a·e^(bx + cx²) thì nhập:   x; x^2")
        else:
            print("\n   Nhập các hàm φ (không kèm a, b, c), cách nhau bởi dấu ;  Hệ số tự do thì ghi 1.")
            print("   Ví dụ: y = ax + b/x  thì nhập:  x; 1/x        y = ax² + b·cos x + c  thì nhập:  x^2; cos(x); 1")
            print("   Viết được: x^2, 1/x, sin(x), cos(x), ln(x), e^x, sqrt(x), x*ln(x), ...")

        def doi(s):
            ds = tach_ham(s)
            if loai == "mu" and any(f.la_hang for f in ds):
                raise ValueError("trên mũ không được có hàm hằng, vì hằng số đã nằm trong a")
            return ds
        phi = hoi("   Các hàm φ: ", None, doi)
    C = Fraction(0)
    if loai in ("mu", "lt"):
        C = hoi("   Hằng số cộng thêm đã biết? (vd: y = a·e^(bx) - 2 thì nhập -2; Enter = không có): ",
                C, thanh_so)
    mh = MoHinh(loai, phi, C)
    print(f"   → Dạng hàm:  y = {mh.viet()}")
    return mh


def bai_giai():
    ten = hoi("\n   Tên bài (vd: Câu 23a; Enter = Bài làm): ", "Bài làm")
    print("\n   Dữ liệu:  1. Nhập tay    2. File Excel / CSV")
    x, y = nhap_file() if chon("   Chọn (Enter = 1): ", ["1", "2"], "1") == "2" else nhap_tay()
    while True:
        mh = nhap_mo_hinh()
        try:
            if len(set(x)) < len(mh.ts):
                raise ValueError(f"cần ít nhất {len(mh.ts)} điểm x khác nhau để tìm {len(mh.ts)} tham số")
            mh.bien_doi_y(y)
            for v in x:
                mh.hang(float(v))
            break
        except (ValueError, OverflowError) as e:
            print(f"   >> Không dùng được dạng hàm này: {e}. Chọn lại.")
    ds_xs = hoi("   Cần tính y tại điểm x* nào? (Enter = không tính): ", [], tach_so)
    nhap_so_le(y)
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    giai(o, ten, mh, x, y, ds_xs, tt)
    print("\n>>> Đã lưu lời giải vào:", o.luu(ten))


def bai_ly_thuyet():
    ds = [("Trường hợp tổng quát, kèm sai số trung bình phương (Câu 22a)", TT_TQ),
          ("Dạng y = a·e^(b₁φ₁(x) + b₂φ₂(x)) (Câu 22b)", TT_MU),
          ("Dạng y = a·x^b (Câu 22b)", TT_LT),
          ("Dạng y = ln(b₁φ₁(x) + ... + bₘφₘ(x))", TT_LN)]
    print()
    for i, (t, _) in enumerate(ds, 1):
        print(f"     {i}. {t}")

    def doi(s):
        r = [int(v) for v in s.replace(",", " ").split()]
        if any(not 1 <= v <= len(ds) for v in r):
            raise ValueError(f"từ 1 đến {len(ds)}")
        return r
    r = hoi("   Chọn (vd: 1 2 3 cho Câu 22; Enter = tất cả): ", list(range(1, len(ds) + 1)), doi)
    ten = hoi("   Tên bài (vd: Câu 22; Enter = Thuật toán): ", "Thuật toán")
    o = BaiLam()
    print("\n")
    o("═" * 78)
    o(ten.upper() + ": THUẬT TOÁN BÌNH PHƯƠNG TỐI THIỂU")
    o("═" * 78)
    in_van_ban(o, [ds[i - 1][1] for i in r])
    print("\n>>> Đã lưu vào:", o.luu(ten))


def main():
    for luong in (sys.stdout, sys.stdin):
        try:
            luong.reconfigure(encoding="utf-8")
        except (AttributeError, ValueError):
            pass
    try:
        while True:
            print("\n" + "=" * 60)
            print("  BÌNH PHƯƠNG TỐI THIỂU: TÌM HÀM THỰC NGHIỆM")
            print("=" * 60)
            print("  1. Xác định hàm thực nghiệm từ bảng dữ liệu")
            print("  2. Viết thuật toán (câu lý thuyết)")
            print("  0. Thoát")
            c = chon("  Chọn (Enter = 1): ", ["0", "1", "2"], "1")
            if c == "0":
                break
            {"1": bai_giai, "2": bai_ly_thuyet}[c]()
    except (Thoat, KeyboardInterrupt):
        print("\nĐã thoát.")


if __name__ == "__main__":
    main()
