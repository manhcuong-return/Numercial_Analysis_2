# -*- coding: utf-8 -*-
"""
NỘI SUY NEWTON VÀ TRUNG TÂM - nhập dữ liệu, in ra lời giải trình bày như bài thi
===================================================================
Cách chạy:   python noi_suy.py
Không cần cài thêm thư viện. Đọc được file .xlsx và .csv.

Làm được các dạng:
  1. Đa thức nội suy Newton tiến / lùi, mốc bất kỳ hoặc cách đều
  2. Tính gần đúng f(x*), f'(x*), f''(x*), ...
  3. Trích xuất k điểm phù hợp từ bảng dữ liệu lớn (file Excel)
  4. Thêm mốc nội suy mới
  5. Viết thuật toán (dạng câu hỏi lý thuyết)
  6. Nội suy trung tâm: Gauss I, Gauss II, Stirling, Bessel
"""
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
# PHẦN 1. CÁC THUẬT TOÁN
# (dùng phân số chính xác nên không có sai số làm tròn khi tính)
# ======================================================================


def bang_ty_sai_phan(x, y):
    """T[i][j] = f[x_(i-j), ..., x_i]. Hàng i ứng với mốc x_i."""
    n = len(x) - 1
    T = [[None] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        T[i][0] = y[i]
    for j in range(1, n + 1):
        for i in range(j, n + 1):
            T[i][j] = (T[i][j - 1] - T[i - 1][j - 1]) / (x[i] - x[i - j])
    return T


def bang_sai_phan(y):
    """D[i][j] = nabla^j y_i = Delta^j y_(i-j)."""
    n = len(y) - 1
    D = [[None] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        D[i][0] = y[i]
    for j in range(1, n + 1):
        for i in range(j, n + 1):
            D[i][j] = D[i][j - 1] - D[i - 1][j - 1]
    return D


def bang_tich(nghiem):
    """Hàng k là hệ số của w_k = (x-r_0)...(x-r_(k-1)), bậc cao trước."""
    w = [Fraction(1)]
    hang = [w]
    for r in nghiem:
        moi = w + [Fraction(0)]
        for i in range(len(w)):
            moi[i + 1] -= r * w[i]
        w = moi
        hang.append(w)
    return hang


def ve_chinh_tac(a, tich):
    """Tổng a_k * w_k(x), trả về hệ số bậc cao trước."""
    n = len(a) - 1
    p = [Fraction(0)] * (n + 1)
    for k in range(n + 1):
        for i, c in enumerate(tich[k]):
            p[n - k + i] += a[k] * c
    return p


def hoocne(p, c, m):
    """Chia liên tiếp cho (x-c). Phần tử cuối của hàng l là P^(l)(c)/l!."""
    hang, cur = [], list(p)
    for _ in range(m + 1):
        if not cur:
            break
        b = [cur[0]]
        for v in cur[1:]:
            b.append(b[-1] * c + v)
        hang.append(b)
        cur = b[:-1]
    return hang


def dao_ham(p, m):
    for _ in range(m):
        n = len(p) - 1
        p = [c * (n - i) for i, c in enumerate(p[:-1])] if n > 0 else [Fraction(0)]
    return p


def tinh_newton(a, nghiem, c):
    """Tính trực tiếp từ dạng Newton (dùng để thử lại)."""
    s, w = Fraction(0), Fraction(1)
    for k, ak in enumerate(a):
        s += ak * w
        if k < len(nghiem):
            w *= c - nghiem[k]
    return s


def buoc_cach_deu(x):
    """Trả về h nếu các mốc cách đều, ngược lại trả về None."""
    if len(x) < 2:
        return None
    h = (x[-1] - x[0]) / (len(x) - 1)
    for i in range(len(x) - 1):
        if abs(x[i + 1] - x[i] - h) > abs(h) * Fraction(1, 10 ** 6):
            return None
    return h


def trich_xuat(x, xs, k):
    """Vị trí đầu m của k mốc liên tiếp bao quanh xs. Trả về (m, thông tin)."""
    N = len(x) - 1
    h = buoc_cach_deu(x)
    if h is not None:
        p = (xs - x[0]) / h
        if k % 2:
            s = math.floor(p + Fraction(1, 2))
            m0 = s - (k - 1) // 2
        else:
            s = math.floor(p)
            m0 = s - k // 2 + 1
        m = max(0, min(m0, N - k + 1))
        return m, dict(h=h, p=p, s=s, m0=m0)
    gan = sorted(sorted(range(N + 1), key=lambda i: abs(x[i] - xs))[:k])
    return gan[0], dict(h=None)


# ======================================================================
# PHẦN 2. ĐỊNH DẠNG SỐ, CÔNG THỨC, BẢNG
# ======================================================================
_TREN = str.maketrans("0123456789-+n", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺ⁿ")
_DUOI = str.maketrans("0123456789-+", "₀₁₂₃₄₅₆₇₈₉₋₊")
SO_LE = 7          # số chữ số thập phân khi in, chương trình sẽ hỏi lại


def mu(k):
    return str(k).translate(_TREN)


def cs(k):
    return str(k).translate(_DUOI)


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


def ngoac(v, f=chinh_xac):
    """Chỉ thêm ngoặc khi là số âm."""
    return f"({f(v)})" if v < 0 else f(v)


def da_thuc(p, bien="x", moi_dong=3, thut="        "):
    n = len(p) - 1
    ds = []
    for i, c in enumerate(p):
        if c == 0:
            continue
        b = n - i
        duoi = "" if b == 0 else bien if b == 1 else bien + mu(b)
        t = so(abs(c))
        if duoi and "·" in t:
            t = f"({t})"
        if duoi and abs(c) == 1:
            t = ""
        dau = ("-" if c < 0 else "") if not ds else (" - " if c < 0 else " + ")
        ds.append(dau + t + duoi)
    if not ds:
        return "0"
    dong = ["".join(ds[i:i + moi_dong]) for i in range(0, len(ds), moi_dong)]
    return ("\n" + thut).join(dong)


def nhan_tu(nghiem, bien="x"):
    s = ""
    for r in nghiem:
        if r == 0:
            s += bien
        else:
            s += f"({bien} {'-' if r > 0 else '+'} {chinh_xac(abs(r))})"
    return s


def dang_newton(a, nghiem, bien="x", thut="        "):
    dong = []
    for k, c in enumerate(a):
        t = so(abs(c))
        if k and "·" in t:
            t = f"({t})"
        nt = nhan_tu(nghiem[:k], bien)
        noi = "·" if nt.startswith(bien) else ""
        dau = ("-" if c < 0 else "") if k == 0 else ("- " if c < 0 else "+ ")
        dong.append(dau + t + noi + nt)
    return ("\n" + thut).join(dong)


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
# PHẦN 3. NỘI DUNG THUẬT TOÁN (viết vào bài thi)
# ======================================================================
TT_TIEN_BK = """\
THUẬT TOÁN: ĐA THỨC NỘI SUY NEWTON TIẾN, MỐC BẤT KỲ

Input : n + 1 điểm (xᵢ, yᵢ), i = 0, 1, ..., n;  xᵢ ≠ xⱼ khi i ≠ j,
        sắp theo thứ tự tăng dần x₀ < x₁ < ... < xₙ.
Output: Pₙ(x) = p₀xⁿ + p₁xⁿ⁻¹ + ... + pₙ.

Bước 1. Lập bảng tỷ sai phân T (cột 0 là cột y):
          với i = 0, ..., n:      T[i][0] := yᵢ
          với j = 1, ..., n:
            với i = j, ..., n:
              T[i][j] := (T[i][j-1] - T[i-1][j-1]) / (xᵢ - xᵢ₋ⱼ)
Bước 2. Lấy hệ số trên ĐƯỜNG CHÉO CHÍNH của bảng:
          aₖ := T[k][k] = f[x₀, x₁, ..., xₖ],   k = 0, ..., n
Bước 3. Lập bảng tích wₖ(x) = (x - x₀)(x - x₁)...(x - xₖ₋₁):
          w₀ := 1
          với k = 0, ..., n-1:    wₖ₊₁(x) := wₖ(x)·(x - xₖ)
          (nếu wₖ có các hệ số c₀, c₁, ..., cₖ thì wₖ₊₁ có các hệ số
           c₀, c₁ - xₖc₀, c₂ - xₖc₁, ..., cₖ - xₖcₖ₋₁, -xₖcₖ)
Bước 4. Kết luận:
          Pₙ(x) := a₀w₀ + a₁w₁(x) + ... + aₙwₙ(x), rồi rút gọn."""

TT_LUI_BK = """\
THUẬT TOÁN: ĐA THỨC NỘI SUY NEWTON LÙI, MỐC BẤT KỲ

Input : n + 1 điểm (xᵢ, yᵢ), i = 0, 1, ..., n;  xᵢ ≠ xⱼ khi i ≠ j,
        sắp theo thứ tự tăng dần x₀ < x₁ < ... < xₙ.
Output: Pₙ(x) = p₀xⁿ + p₁xⁿ⁻¹ + ... + pₙ.

Bước 1. Lập bảng tỷ sai phân T (cột 0 là cột y):
          với i = 0, ..., n:      T[i][0] := yᵢ
          với j = 1, ..., n:
            với i = j, ..., n:
              T[i][j] := (T[i][j-1] - T[i-1][j-1]) / (xᵢ - xᵢ₋ⱼ)
Bước 2. Lấy hệ số trên HÀNG CUỐI của bảng:
          bₖ := T[n][k] = f[xₙ, xₙ₋₁, ..., xₙ₋ₖ],   k = 0, ..., n
Bước 3. Lập bảng tích vₖ(x) = (x - xₙ)(x - xₙ₋₁)...(x - xₙ₋ₖ₊₁):
          v₀ := 1
          với k = 0, ..., n-1:    vₖ₊₁(x) := vₖ(x)·(x - xₙ₋ₖ)
Bước 4. Kết luận:
          Pₙ(x) := b₀v₀ + b₁v₁(x) + ... + bₙvₙ(x), rồi rút gọn."""

TT_TIEN_CD = """\
THUẬT TOÁN: ĐA THỨC NỘI SUY NEWTON TIẾN, MỐC CÁCH ĐỀU

Input : n + 1 điểm (xᵢ, yᵢ) với xᵢ = x₀ + i·h, i = 0, 1, ..., n.
Output: Pₙ(x₀ + th) = q₀tⁿ + q₁tⁿ⁻¹ + ... + qₙ,  trong đó t = (x - x₀)/h.

Bước 1. Lập bảng sai phân D (cột 0 là cột y):
          với i = 0, ..., n:      D[i][0] := yᵢ
          với j = 1, ..., n:
            với i = j, ..., n:    D[i][j] := D[i][j-1] - D[i-1][j-1]
Bước 2. Lấy sai phân tiến trên ĐƯỜNG CHÉO CHÍNH:
          Δᵏy₀ := D[k][k];        aₖ := Δᵏy₀ / k!,   k = 0, ..., n
Bước 3. Lập bảng tích wₖ(t) = t(t - 1)...(t - k + 1):
          w₀ := 1
          với k = 0, ..., n-1:    wₖ₊₁(t) := wₖ(t)·(t - k)
Bước 4. Kết luận:
          Pₙ(x₀ + th) := a₀w₀ + a₁w₁(t) + ... + aₙwₙ(t), rồi rút gọn."""

TT_LUI_CD = """\
THUẬT TOÁN: ĐA THỨC NỘI SUY NEWTON LÙI, MỐC CÁCH ĐỀU

Input : n + 1 điểm (xᵢ, yᵢ) với xᵢ = x₀ + i·h, i = 0, 1, ..., n.
Output: Pₙ(xₙ + th) = q₀tⁿ + q₁tⁿ⁻¹ + ... + qₙ,  trong đó t = (x - xₙ)/h.

Bước 1. Lập bảng sai phân D (cột 0 là cột y):
          với i = 0, ..., n:      D[i][0] := yᵢ
          với j = 1, ..., n:
            với i = j, ..., n:    D[i][j] := D[i][j-1] - D[i-1][j-1]
Bước 2. Lấy sai phân lùi trên HÀNG CUỐI:
          ∇ᵏyₙ := D[n][k];        bₖ := ∇ᵏyₙ / k!,   k = 0, ..., n
Bước 3. Lập bảng tích vₖ(t) = t(t + 1)...(t + k - 1):
          v₀ := 1
          với k = 0, ..., n-1:    vₖ₊₁(t) := vₖ(t)·(t + k)
Bước 4. Kết luận:
          Pₙ(xₙ + th) := b₀v₀ + b₁v₁(t) + ... + bₙvₙ(t), rồi rút gọn."""

TT_TRICH_CD = """\
THUẬT TOÁN: TRÍCH XUẤT k ĐIỂM NỘI SUY PHÙ HỢP, MỐC CÁCH ĐỀU

Ý tưởng: sai số nội suy tỷ lệ với |(x* - x₀)(x* - x₁)...(x* - xₙ)|, nên chọn
         k mốc liên tiếp gần x* nhất, sao cho x* nằm ở khoảng giữa các mốc đó.

Input : N + 1 điểm (xᵢ, yᵢ), xᵢ = x₀ + i·h, i = 0, ..., N;
        điểm x* ∈ [x₀, x_N];  số điểm cần lấy k, 1 ≤ k ≤ N + 1.
Output: k điểm (xᵢ, yᵢ), i = m, m+1, ..., m+k-1.

Bước 1. h := x₁ - x₀;   p := (x* - x₀)/h.
Bước 2. Tìm chỉ số đầu m  ([a] là phần nguyên của a):
          - k lẻ  :  s := [p + 0.5]   (x_s là mốc gần x* nhất)
                     m := s - (k - 1)/2
          - k chẵn:  s := [p]         (x_s ≤ x* < x_s+1)
                     m := s - k/2 + 1
Bước 3. Xử lý khi x* ở gần đầu hoặc cuối bảng:
          nếu m < 0          thì m := 0
          nếu m > N - k + 1  thì m := N - k + 1
Bước 4. Xuất các điểm (x_m, y_m), (x_m+1, y_m+1), ..., (x_m+k-1, y_m+k-1)."""

TT_TRICH_BK = """\
THUẬT TOÁN: TRÍCH XUẤT k ĐIỂM NỘI SUY PHÙ HỢP, MỐC BẤT KỲ

Ý tưởng: sai số nội suy tỷ lệ với |(x* - x₀)(x* - x₁)...(x* - xₙ)|, nên chọn
         k mốc gần x* nhất.

Input : N + 1 điểm (xᵢ, yᵢ), i = 0, ..., N;  điểm x*;  số điểm k ≤ N + 1.
Output: k điểm có mốc gần x* nhất, sắp theo thứ tự tăng dần của x.

Bước 1. Tính khoảng cách dᵢ := |xᵢ - x*|, i = 0, ..., N.
Bước 2. Sắp xếp các điểm theo dᵢ tăng dần, lấy k điểm đầu tiên.
Bước 3. Sắp xếp lại k điểm đã lấy theo thứ tự x tăng dần rồi xuất."""

TT_HOOCNE = """\
THUẬT TOÁN: TÍNH GIÁ TRỊ VÀ ĐẠO HÀM CỦA ĐA THỨC TẠI ĐIỂM c (HOOCNE)

Input : P(z) = p₀zⁿ + p₁zⁿ⁻¹ + ... + pₙ;  điểm c;  cấp đạo hàm m ≤ n.
Output: P(c), P'(c), ..., P⁽ᵐ⁾(c).

Bước 1. Với l = 0, 1, ..., m:
          b₀ := p₀;   bᵢ := bᵢ₋₁·c + pᵢ,   i = 1, ..., n - l
          P⁽ˡ⁾(c) := l!·b_(n-l)          (phần tử cuối của hàng)
          p := (b₀, b₁, ..., b_(n-l-1))   (thương, dùng cho lần chia sau)
Bước 2. Nếu z là biến t = (x - x₀)/h (hoặc u = t - 1/2) thì chia thêm cho hˡ:
          f⁽ˡ⁾(x*) ≈ P⁽ˡ⁾(c) / hˡ,  c = t* (hoặc u*)."""

TT_THEM = """\
THUẬT TOÁN: THÊM MỘT MỐC NỘI SUY VÀO ĐA THỨC NEWTON ĐÃ CÓ

Input : bảng tỷ sai phân T của x₀, ..., xₙ;  đa thức Pₙ(x);
        tích wₙ(x) = (x - x₀)...(x - xₙ₋₁);  điểm mới (xₙ₊₁, yₙ₊₁).
Output: Pₙ₊₁(x).

Bước 1. Kiểm tra xₙ₊₁ khác mọi mốc cũ.
Bước 2. Thêm đúng MỘT hàng vào bảng tỷ sai phân, các hàng cũ giữ nguyên:
          T[n+1][0] := yₙ₊₁
          với j = 1, ..., n+1:
            T[n+1][j] := (T[n+1][j-1] - T[n][j-1]) / (xₙ₊₁ - xₙ₊₁₋ⱼ)
Bước 3. wₙ₊₁(x) := wₙ(x)·(x - xₙ).
Bước 4. Pₙ₊₁(x) := Pₙ(x) + T[n+1][n+1]·wₙ₊₁(x)."""


# ======================================================================
# PHẦN 4. TRÌNH BÀY LỜI GIẢI
# ======================================================================
def ten_dh(m, f="f", bien="x*"):
    return f"{f}{chr(39) * m if m <= 2 else '⁽' + mu(m) + '⁾'}({bien})"


def ky_hieu(o, lui, deu, trich, co_diem, them=False):
    o.muc("I. KÍ HIỆU VÀ CÔNG THỨC")
    o()
    o("  xᵢ, yᵢ       : mốc nội suy và giá trị hàm tại mốc, yᵢ = f(xᵢ), i = 0, ..., n")
    o("  n            : bậc tối đa của đa thức nội suy (có n + 1 mốc)")
    o("  Pₙ(x)        : đa thức nội suy, bậc không quá n, thỏa mãn Pₙ(xᵢ) = yᵢ")
    if co_diem:
        o("  x*           : điểm cần tính gần đúng (đề bài kí hiệu x hoặc x̄)")
    if trich:
        o("  k            : số điểm trích từ bảng dữ liệu, khi đó n = k - 1")
    if deu:
        o("  h            : khoảng cách giữa hai mốc liên tiếp, xᵢ = x₀ + i·h")
        if lui:
            o("  t            : biến mới, t = (x - xₙ)/h")
            o("  ∇ᵏyₙ         : sai phân lùi cấp k,  ∇yᵢ = yᵢ - yᵢ₋₁,  ∇ᵏyᵢ = ∇ᵏ⁻¹yᵢ - ∇ᵏ⁻¹yᵢ₋₁")
        else:
            o("  t            : biến mới, t = (x - x₀)/h")
            o("  Δᵏy₀         : sai phân tiến cấp k, Δyᵢ = yᵢ₊₁ - yᵢ,  Δᵏyᵢ = Δᵏ⁻¹yᵢ₊₁ - Δᵏ⁻¹yᵢ")
    else:
        o("  f[xᵢ, xᵢ₊₁]  : tỷ sai phân (tỷ hiệu) cấp 1")
        o("  f[x₀,...,xₖ] : tỷ sai phân cấp k")
    if not deu:
        o()
        o("  Công thức tỷ sai phân:")
        o("      f[x₀, x₁] = (y₁ - y₀) / (x₁ - x₀)")
        o("      f[x₀, ..., xₖ] = (f[x₁, ..., xₖ] - f[x₀, ..., xₖ₋₁]) / (xₖ - x₀)")
    o()
    if deu and lui:
        o("  Công thức Newton lùi, mốc cách đều:")
        o("      Pₙ(xₙ + th) = yₙ + (∇yₙ/1!)·t + (∇²yₙ/2!)·t(t + 1) + ...")
        o("                    + (∇ⁿyₙ/n!)·t(t + 1)...(t + n - 1)")
    elif deu:
        o("  Công thức Newton tiến, mốc cách đều:")
        o("      Pₙ(x₀ + th) = y₀ + (Δy₀/1!)·t + (Δ²y₀/2!)·t(t - 1) + ...")
        o("                    + (Δⁿy₀/n!)·t(t - 1)...(t - n + 1)")
    elif lui:
        o("  Công thức Newton lùi, mốc bất kỳ:")
        o("      Pₙ(x) = yₙ + f[xₙ, xₙ₋₁](x - xₙ) + f[xₙ, xₙ₋₁, xₙ₋₂](x - xₙ)(x - xₙ₋₁) + ...")
        o("              + f[xₙ, ..., x₀](x - xₙ)(x - xₙ₋₁)...(x - x₁)")
    else:
        o("  Công thức Newton tiến, mốc bất kỳ:")
        o("      Pₙ(x) = y₀ + f[x₀, x₁](x - x₀) + f[x₀, x₁, x₂](x - x₀)(x - x₁) + ...")
        o("              + f[x₀, ..., xₙ](x - x₀)(x - x₁)...(x - xₙ₋₁)")
    if them:
        o()
        o("  Khi thêm mốc xₙ₊₁:")
        o("      Pₙ₊₁(x) = Pₙ(x) + f[x₀, ..., xₙ₊₁](x - x₀)(x - x₁)...(x - xₙ)")
    if co_diem:
        o()
        o("  Tính gần đúng:  f(x*) ≈ Pₙ(x*),   f⁽ᵐ⁾(x*) ≈ Pₙ⁽ᵐ⁾(x*)" +
          ("  với  Pₙ⁽ᵐ⁾(x*) = (1/hᵐ)·dᵐPₙ/dtᵐ tại t*" if deu else ""))


def in_thuat_toan(o, ds):
    for i, t in enumerate(ds):
        if i:
            o()
            o("─" * 78)
        o()
        o("\n".join("  " + d if d else "" for d in t.split("\n")))


def in_trich(o, X, Y, xs, k, tam=0):
    """tam: vị trí của x₀ trong các điểm trích được (0 với Newton)."""
    m, tt = trich_xuat(X, xs, k)
    N = len(X) - 1
    x, y = X[m:m + k], Y[m:m + k]
    o.y(f"Bước 1. Trích xuất {k} điểm nội suy phù hợp với x* = {chinh_xac(xs)}")
    o(f"  Bảng dữ liệu có N + 1 = {N + 1} điểm, x₀ = {chinh_xac(X[0])}, "
      f"x{cs(N)} = {chinh_xac(X[-1])}.")
    if tt["h"] is not None:
        h, p, s, m0 = tt["h"], tt["p"], tt["s"], tt["m0"]
        o(f"  Các mốc cách đều với h = {so(h)}.")
        o(f"  p = (x* - x₀)/h = ({chinh_xac(xs)} - {ngoac(X[0])})/{so(h)} = {so(p)}")
        if k % 2:
            o(f"  k = {k} lẻ:  s = [p + 0.5] = [{so(p + Fraction(1, 2))}] = {s}"
              + (f", mốc gần x* nhất là x{cs(s)} = {chinh_xac(X[s])}." if 0 <= s <= N else "."))
            o(f"           m = s - (k - 1)/2 = {s} - {(k - 1) // 2} = {m0}")
        else:
            o(f"  k = {k} chẵn: s = [p] = [{so(p)}] = {s}"
              + (f", x{cs(s)} = {chinh_xac(X[s])} ≤ x* < x{cs(s + 1)} = {chinh_xac(X[s + 1])}."
                 if 0 <= s < N else "."))
            o(f"             m = s - k/2 + 1 = {s} - {k // 2} + 1 = {m0}")
        if m0 < 0:
            o(f"  Vì m = {m0} < 0 (x* gần đầu bảng) nên lấy m = 0.")
        elif m0 > N - k + 1:
            o(f"  Vì m = {m0} > N - k + 1 = {N - k + 1} (x* gần cuối bảng) nên lấy m = {N - k + 1}.")
        o(f"  Vậy lấy các điểm có chỉ số i = {m}, ..., {m + k - 1} trong bảng ban đầu:")
    else:
        o("  Các mốc không cách đều nên chọn k mốc có |xᵢ - x*| nhỏ nhất:")
    o()
    o(bang(["i cũ", "i mới", "x", "y", "|x - x*|"],
           [[m + i, i - tam, chinh_xac(x[i]), chinh_xac(y[i]), chinh_xac(abs(x[i] - xs))]
            for i in range(k)]))
    if tam:
        return x, y
    o()
    o(f"  Đánh số lại từ 0, ta có n = {k - 1}, x₀ = {chinh_xac(x[0])}, "
      f"x{cs(k - 1)} = {chinh_xac(x[-1])}.")
    return x, y


def in_bang_hieu(o, x, y, lui, deu, h, buoc):
    """Bước lập bảng tỷ sai phân / sai phân. Trả về hệ số và nghiệm."""
    n = len(x) - 1
    if deu:
        T = bang_sai_phan(y)
        o.y(f"Bước {buoc}. Lập bảng sai phân")
        o(f"  Các mốc cách đều với h = {so(h)}. Trong bảng, ô ở hàng i, cột cấp j là")
        o("      ∇ʲyᵢ = Δʲyᵢ₋ⱼ = (ô bên trái) - (ô bên trái, hàng trên).")
        if n >= 1:
            o(f"  Ví dụ: Δy₀ = ∇y₁ = y₁ - y₀ = {chinh_xac(y[1])} - {ngoac(y[0])} = {so(T[1][1])}")
        if n >= 2:
            o(f"         Δ²y₀ = ∇²y₂ = Δy₁ - Δy₀ = {so(T[2][1])} - {ngoac(T[1][1], so)} = {so(T[2][2])}")
        td = ["i", "x", "y"] + [f"cấp {j}" for j in range(1, n + 1)]
    else:
        T = bang_ty_sai_phan(x, y)
        o.y(f"Bước {buoc}. Lập bảng tỷ sai phân")
        o("  Trong bảng, ô ở hàng i, cột cấp j là f[xᵢ₋ⱼ, ..., xᵢ]")
        o("      = [(ô bên trái) - (ô bên trái, hàng trên)] / (xᵢ - xᵢ₋ⱼ).")
        if n >= 1:
            o(f"  Ví dụ: f[x₀,x₁] = ({chinh_xac(y[1])} - {ngoac(y[0])}) / "
              f"({chinh_xac(x[1])} - {ngoac(x[0])}) = {so(T[1][1])}")
        if n >= 2:
            o(f"         f[x₁,x₂] = ({chinh_xac(y[2])} - {ngoac(y[1])}) / "
              f"({chinh_xac(x[2])} - {ngoac(x[1])}) = {so(T[2][1])}")
            o(f"         f[x₀,x₁,x₂] = ({so(T[2][1])} - {ngoac(T[1][1], so)}) / "
              f"({chinh_xac(x[2])} - {ngoac(x[0])}) = {so(T[2][2])}")
        td = ["i", "x", "y"] + [f"cấp {j}" for j in range(1, n + 1)]
    o()

    def o_bang(i, j):
        if j > i:
            return ""
        v = chinh_xac(T[i][0]) if j == 0 else so(T[i][j])
        return "[" + v + "]" if (i == n if lui else i == j) else v
    o(bang(td, [[i, chinh_xac(x[i])] + [o_bang(i, j) for j in range(n + 1)]
                for i in range(n + 1)], cot_dau=2))
    o()
    o("  Các số trong ngoặc vuông [ ] ("
      + ("hàng cuối" if lui else "đường chéo chính")
      + ") là các số dùng để viết đa thức.")
    he = [T[n][k] if lui else T[k][k] for k in range(n + 1)]
    if deu:
        a = [he[k] / math.factorial(k) for k in range(n + 1)]
        nghiem = [Fraction(-k if lui else k) for k in range(n)]
    else:
        a = he
        nghiem = [x[n - k] if lui else x[k] for k in range(n)]
    return T, he, a, nghiem


def in_da_thuc(o, x, he, a, nghiem, lui, deu, h, buoc):
    n = len(x) - 1
    ten, bien = ("Newton lùi" if lui else "Newton tiến"), ("t" if deu else "x")
    c, w = ("b", "v") if lui else ("a", "w")
    o.y(f"Bước {buoc}. Viết đa thức nội suy {ten}")
    if deu:
        goc = f"x{cs(n)}" if lui else "x₀"
        g = x[-1] if lui else x[0]
        o(f"  Đặt t = (x - {goc})/h = (x - {ngoac(g)})/{so(h)}.")
        o(f"  Hệ số {c}ₖ = {'∇ᵏy' + cs(n) if lui else 'Δᵏy₀'}/k!:")
        o()
        o(bang(["k", "∇ᵏy" + cs(n) if lui else "Δᵏy₀", "k!", c + "ₖ"],
               [[k, so(he[k]), math.factorial(k), so(a[k])] for k in range(n + 1)]))
        o()
        goc_ten = f"P{cs(n)}({goc} + th)"
    else:
        goc_ten = f"P{cs(n)}(x)"
    o(f"  {goc_ten} =")
    o("        " + dang_newton(a, nghiem, bien))

    o.y(f"Bước {buoc + 1}. Lập bảng tích và rút gọn về dạng chính tắc")
    ct = f"{w}ₖ₊₁({bien}) = {w}ₖ({bien})·"
    ct += (f"(t {'+' if lui else '-'} k)" if deu else f"(x - {'xₙ₋ₖ' if lui else 'xₖ'})")
    o(f"  {w}₀ = 1,  {ct}")
    o(f"  Mỗi hàng ghi các hệ số của {w}ₖ({bien}), cột cuối ghi hệ số nhân {c}ₖ:")
    o()
    tich = bang_tich(nghiem)
    td = ["k", "nhân với"] + [bien + mu(b) if b > 1 else bien if b == 1 else "1"
                              for b in range(n, -1, -1)] + [c + "ₖ"]
    o(bang(td, [[k, "" if k == 0 else nhan_tu([nghiem[k - 1]], bien)] +
                ["0"] * (n - k) + [so(v) for v in tich[k]] + [so(a[k])]
                for k in range(n + 1)], cot_dau=2))
    p = ve_chinh_tac(a, tich)
    o()
    o(f"  Nhân mỗi hàng với {c}ₖ rồi cộng theo cột:")
    o()
    o(f"  P{cs(n)}({bien}) = " + da_thuc(p, bien))
    if deu:
        o(f"  với t = (x - {ngoac(g)})/{so(h)}.")
    return p, tich


def in_tinh(o, p, a, nghiem, x, y, xs, cap, lui, deu, h, buoc, tam=None):
    """Tính f(x*) và các đạo hàm bằng sơ đồ Hoocne. tam: dùng cho nội suy trung tâm."""
    n = len(p) - 1
    bien = tam["bien"] if tam else "t" if deu else "x"
    muc_tieu = ", ".join([ten_dh(0)] + [ten_dh(m) for m in cap])
    o.y(f"Bước {buoc}. Tính gần đúng {muc_tieu} tại x* = {chinh_xac(xs)}")
    if not min(x) <= xs <= max(x):
        o(f"  Lưu ý: x* nằm NGOÀI đoạn [{chinh_xac(min(x))}, {chinh_xac(max(x))}] (ngoại suy) "
          "nên sai số có thể lớn.")
        if min(abs(xs - min(x)), abs(xs - max(x))) > max(x) - min(x):
            o("  x* ở quá xa bảng dữ liệu nên kết quả dưới đây chỉ là giá trị của đa thức,")
            o("  không xấp xỉ được f(x*). Có thể đề ghi nhầm x*.")
        o()
    if tam:
        c = tam["c"]
        for d in tam["dong"]:
            o(d)
    elif deu:
        g = x[-1] if lui else x[0]
        c = (xs - g) / h
        o(f"  t* = (x* - {'x' + cs(n) if lui else 'x₀'})/h = ({chinh_xac(xs)} - "
          f"{ngoac(g)})/{so(h)} = {so(c)}")
    else:
        c = xs
    ten_c = f"{bien}* = {so(c)}"
    M = max([0] + cap)
    M_tinh = min(M, n)
    H = hoocne(p, c, M_tinh)
    o(f"  Dùng sơ đồ Hoocne với {ten_c}: bᵢ = bᵢ₋₁·{bien}* + (hệ số cùng cột hàng trên).")
    o("  Số cuối của hàng l (trong ngoặc) bằng P⁽ˡ⁾/l!, l = 0, 1, 2, ...")
    o()
    td = ["hàng"] + [bien + mu(b) if b > 1 else bien if b == 1 else "1" for b in range(n, -1, -1)]
    hang = [["hệ số"] + [so(v) for v in p]]
    for l, b in enumerate(H):
        hang.append([f"l = {l}"] + [so(v) for v in b[:-1]] + [f"[{so(b[-1])}]"] + [""] * l)
    o(bang(td, hang))
    o()
    kq = []
    gt = H[0][-1]
    o(f"  • f(x*) ≈ P{cs(n)}({bien}*) = {so(gt)}")
    kq.append((0, gt))
    for m in cap:
        o()
        if m > n:
            o(f"  • {ten_dh(m)} ≈ 0 vì P{cs(n)} có bậc không quá {n} < {m} "
              "(cần thêm mốc nội suy để tính cấp này).")
            kq.append((m, Fraction(0)))
            continue
        v = math.factorial(m) * H[m][-1]
        dhp = dao_ham(p, m)
        ten = f"P{cs(n)}{chr(39) * m if m <= 2 else '⁽' + mu(m) + '⁾'}"
        o(f"  • Đạo hàm cấp {m}:  {ten}({bien}) = " + da_thuc(dhp, bien, thut=" " * 12))
        if deu:
            o(f"    {ten}({bien}*) = {m}!·({so(H[m][-1])}) = {so(v)}")
            kqm = v / h ** m
            hm = "h" if m == 1 else "h" + mu(m)
            o(f"    {ten_dh(m)} ≈ {ten}({bien}*)/{hm} = {so(v)}/{so(h ** m)} = {so(kqm)}")
        else:
            kqm = v
            o(f"    {ten_dh(m)} ≈ {ten}(x*) = {m}!·({so(H[m][-1])}) = {so(kqm)}")
        kq.append((m, kqm))
    tl = tam["thu"] if tam else tinh_newton(a, nghiem, c)
    assert tl == gt
    o()
    if tam:
        o(f"  Thử lại: đa thức nội suy Newton trên cùng các mốc cũng cho {so(tl)}")
        o("  (đa thức nội suy bậc không quá n qua n + 1 điểm là duy nhất).")
        return kq
    o(f"  Thử lại: thay {ten_c} trực tiếp vào dạng Newton ở trên cũng được {so(tl)}.")
    return kq


def ket_luan(o, n, p, x, h, lui, deu, ket_qua, tam=None):
    o.muc("KẾT LUẬN")
    o()
    bien = tam[0] if tam else "t" if deu else "x"
    o(f"  P{cs(n)}({bien}) = " + da_thuc(p, bien))
    if tam:
        o(f"  với {tam[1]}")
    elif deu:
        g = x[-1] if lui else x[0]
        o(f"  với t = (x - {ngoac(g)})/{so(h)}")
    for xs, kq in ket_qua:
        o()
        for m, v in kq:
            o(f"  {ten_dh(m, bien=chinh_xac(xs))} ≈ {so(v)}")
    o()
    o("  (Máy tính giữ đủ chữ số khi tính, chỉ làm tròn khi viết ra.)")


def giai(o, ten, X, Y, lui, kieu, k, ds_xs, cap, co_tt):
    """kieu: 'deu', 'bk' hoặc 'auto'."""
    trich = k is not None and k < len(X)
    if trich:
        m, _ = trich_xuat(X, ds_xs[0], k)
        x0 = X[m:m + k]
    else:
        x0 = X
    h = buoc_cach_deu(x0)
    deu = h is not None and kieu != "bk"
    o("═" * 78)
    o(f"{ten.upper()}: ĐA THỨC NỘI SUY NEWTON {'LÙI' if lui else 'TIẾN'}"
      f" ({'MỐC CÁCH ĐỀU' if deu else 'MỐC BẤT KỲ'})")
    o("═" * 78)
    o()
    o("Cho bảng dữ liệu:")
    o()
    o(bang_du_lieu(X, Y))
    if ds_xs:
        yc = ", ".join([ten_dh(0)] + [ten_dh(m) for m in cap])
        o()
        o(f"Yêu cầu: " + (f"trích {k} điểm phù hợp, " if trich else "")
          + f"tìm đa thức nội suy, tính {yc} tại x* = " + ", ".join(chinh_xac(v) for v in ds_xs))
    ky_hieu(o, lui, deu, trich, bool(ds_xs))
    if co_tt:
        o.muc("II. THUẬT TOÁN")
        ds = []
        if trich:
            ds.append(TT_TRICH_CD if buoc_cach_deu(X) is not None else TT_TRICH_BK)
        ds.append((TT_LUI_CD if lui else TT_TIEN_CD) if deu else (TT_LUI_BK if lui else TT_TIEN_BK))
        if ds_xs:
            ds.append(TT_HOOCNE)
        in_thuat_toan(o, ds)
    o.muc(f"{'III' if co_tt else 'II'}. LỜI GIẢI CHI TIẾT")
    buoc = 1
    x, y = X, Y
    if trich:
        x, y = in_trich(o, X, Y, ds_xs[0], k)
        buoc = 2
    T, he, a, ng = in_bang_hieu(o, x, y, lui, deu, h, buoc)
    p, tich = in_da_thuc(o, x, he, a, ng, lui, deu, h, buoc + 1)
    kq = []
    for i, xs in enumerate(ds_xs):
        kq.append((xs, in_tinh(o, p, a, ng, x, y, xs, cap, lui, deu, h, buoc + 3 + i)))
    ket_luan(o, len(x) - 1, p, x, h, lui, deu, kq)
    return kq


def giai_them_moc(o, ten, x, y, moi, ds_xs, cap, co_tt):
    o("═" * 78)
    o(f"{ten.upper()}: THÊM MỐC NỘI SUY VÀO ĐA THỨC NEWTON TIẾN")
    o("═" * 78)
    o()
    o("Cho bảng dữ liệu:")
    o()
    o(bang_du_lieu(x, y))
    o()
    o("Thêm lần lượt các điểm: " + ", ".join(f"({chinh_xac(a)}; {chinh_xac(b)})" for a, b in moi))
    ky_hieu(o, False, False, False, bool(ds_xs), them=True)
    if co_tt:
        o.muc("II. THUẬT TOÁN")
        in_thuat_toan(o, [TT_TIEN_BK, TT_THEM] + ([TT_HOOCNE] if ds_xs else []))
    o.muc(f"{'III' if co_tt else 'II'}. LỜI GIẢI CHI TIẾT")
    T, he, a, ng = in_bang_hieu(o, x, y, False, False, None, 1)
    p, tich = in_da_thuc(o, x, he, a, ng, False, False, None, 2)
    x, y = list(x), list(y)
    buoc = 4
    for xm, ym in moi:
        n = len(x) - 1
        x.append(xm)
        y.append(ym)
        T = bang_ty_sai_phan(x, y)
        N = n + 1
        o.y(f"Bước {buoc}. Thêm mốc x{cs(N)} = {chinh_xac(xm)}, y{cs(N)} = {chinh_xac(ym)}")
        o("  Giữ nguyên bảng cũ, chỉ tính thêm một hàng:")
        o()
        o(bang(["i", "x", "y"] + [f"cấp {j}" for j in range(1, N + 1)],
               [[i, chinh_xac(x[i]), chinh_xac(y[i])] + [so(T[i][j]) for j in range(1, N + 1)]
                for i in (n, N) if i == N] if n == 0 else
               [[i, chinh_xac(x[i]), chinh_xac(y[i])] +
                [so(T[i][j]) if j <= i else "" for j in range(1, N + 1)] for i in (n, N)],
               cot_dau=2))
        o("  (hàng trên là hàng cuối của bảng cũ, hàng dưới là hàng mới)")
        aN = T[N][N]
        ng = x[:N]
        a = [T[i][i] for i in range(N + 1)]
        tich = bang_tich(ng)
        cu = p
        p = ve_chinh_tac(a, tich)
        o()
        o(f"  Hệ số mới: a{cs(N)} = f[x₀, ..., x{cs(N)}] = {so(aN)}")
        o(f"  w{cs(N)}(x) = {nhan_tu(ng)}")
        o("        = " + da_thuc(tich[N]))
        o()
        o(f"  P{cs(N)}(x) = P{cs(n)}(x) + ({so(aN)})·w{cs(N)}(x)")
        o("        = " + da_thuc(p))
        assert p == [aN * tich[N][0]] + [u + aN * v for u, v in zip(cu, tich[N][1:])]
        buoc += 1
    kq = []
    for xs in ds_xs:
        kq.append((xs, in_tinh(o, p, a, ng, x, y, xs, cap, False, False, None, buoc)))
        buoc += 1
    ket_luan(o, len(x) - 1, p, x, None, False, False, kq)
    return kq


# ======================================================================
# PHẦN 5. NỘI SUY TRUNG TÂM: GAUSS I, GAUSS II, STIRLING, BESSEL
# ======================================================================
TEN_TT = {"g1": "GAUSS I", "g2": "GAUSS II", "st": "STIRLING", "be": "BESSEL"}

TT_G1 = """\
THUẬT TOÁN: THIẾT LẬP ĐA THỨC NỘI SUY GAUSS I

Input : số mốc lẻ, 2m + 1 điểm (xᵢ, yᵢ), i = -m, ..., 0, ..., m, mốc cách đều
        xᵢ = x₀ + i·h, x₀ là mốc chính giữa.
Output: P(x₀ + th) = q₀t²ᵐ + q₁t²ᵐ⁻¹ + ... ,  t = (x - x₀)/h.

Thứ tự kết nạp mốc (PHẢI trước): x₀ → x₁ → x₋₁ → x₂ → x₋₂ → ...

Bước 1. Lập bảng sai phân D, D[i][j] = Δʲyᵢ:
          với i = -m, ..., m:          D[i][0] := yᵢ
          với j = 1, ..., 2m:
            với i = -m, ..., m - j:    D[i][j] := D[i+1][j-1] - D[i][j-1]
Bước 2. Lấy các sai phân y₀, Δy₀, Δ²y₋₁, Δ³y₋₁, Δ⁴y₋₂, Δ⁵y₋₂, ...:
          aₖ := D[-[k/2]][k] / k!,     k = 0, ..., 2m   ([.] là phần nguyên)
Bước 3. Lập bảng tích với các nghiệm r = 0, 1, -1, 2, -2, ...:
          rₖ := (k + 1)/2 nếu k lẻ;    rₖ := -k/2 nếu k chẵn
          w₀ := 1;   wₖ₊₁(t) := wₖ(t)·(t - rₖ),   k = 0, ..., 2m - 1
Bước 4. P(x₀ + th) := a₀w₀ + a₁w₁(t) + ... + a₂ₘw₂ₘ(t), rồi rút gọn."""

TT_G2 = """\
THUẬT TOÁN: THIẾT LẬP ĐA THỨC NỘI SUY GAUSS II

Input : số mốc lẻ, 2m + 1 điểm (xᵢ, yᵢ), i = -m, ..., 0, ..., m, mốc cách đều
        xᵢ = x₀ + i·h, x₀ là mốc chính giữa.
Output: P(x₀ + th) = q₀t²ᵐ + q₁t²ᵐ⁻¹ + ... ,  t = (x - x₀)/h.

Thứ tự kết nạp mốc (TRÁI trước): x₀ → x₋₁ → x₁ → x₋₂ → x₂ → ...

Bước 1. Lập bảng sai phân D, D[i][j] = Δʲyᵢ:
          với i = -m, ..., m:          D[i][0] := yᵢ
          với j = 1, ..., 2m:
            với i = -m, ..., m - j:    D[i][j] := D[i+1][j-1] - D[i][j-1]
Bước 2. Lấy các sai phân y₀, Δy₋₁, Δ²y₋₁, Δ³y₋₂, Δ⁴y₋₂, Δ⁵y₋₃, ...:
          aₖ := D[-[(k+1)/2]][k] / k!, k = 0, ..., 2m   ([.] là phần nguyên)
Bước 3. Lập bảng tích với các nghiệm r = 0, -1, 1, -2, 2, ...:
          rₖ := -(k + 1)/2 nếu k lẻ;   rₖ := k/2 nếu k chẵn
          w₀ := 1;   wₖ₊₁(t) := wₖ(t)·(t - rₖ),   k = 0, ..., 2m - 1
Bước 4. P(x₀ + th) := a₀w₀ + a₁w₁(t) + ... + a₂ₘw₂ₘ(t), rồi rút gọn."""

TT_ST = """\
THUẬT TOÁN: THIẾT LẬP ĐA THỨC NỘI SUY STIRLING

Ý tưởng: Stirling = (Gauss I + Gauss II)/2.

Input : số mốc lẻ, 2m + 1 điểm (xᵢ, yᵢ), i = -m, ..., 0, ..., m, mốc cách đều
        xᵢ = x₀ + i·h, x₀ là mốc chính giữa.
Output: P(x₀ + th),  t = (x - x₀)/h.

Bước 1. Lập bảng sai phân D, D[i][j] = Δʲyᵢ:
          với i = -m, ..., m:          D[i][0] := yᵢ
          với j = 1, ..., 2m:
            với i = -m, ..., m - j:    D[i][j] := D[i+1][j-1] - D[i][j-1]
Bước 2. Tính hệ số:
          c₀ := y₀;   với i = 1, ..., m:
            c₂ᵢ₋₁ := (Δ²ⁱ⁻¹y₋ᵢ₊₁ + Δ²ⁱ⁻¹y₋ᵢ) / (2·(2i-1)!)     (bậc lẻ: lấy trung bình)
            c₂ᵢ   := Δ²ⁱy₋ᵢ / (2i)!                          (bậc chẵn)
Bước 3. Đặt s = t². Lập bảng tích:
          W₀ := 1;    Wᵢ(s) := Wᵢ₋₁(s)·(s - i²),   i = 1, ..., m - 1
Bước 4. Phần bậc lẻ  : B(s) := c₁W₀ + c₃W₁(s) + ... + c₂ₘ₋₁Wₘ₋₁(s)
        Phần bậc chẵn: A(s) := c₀ + s·[c₂W₀ + c₄W₁(s) + ... + c₂ₘWₘ₋₁(s)]
Bước 5. P(x₀ + th) := A(t²) + t·B(t²)."""

TT_BE = """\
THUẬT TOÁN: THIẾT LẬP ĐA THỨC NỘI SUY BESSEL

Ý tưởng: Bessel = (Gauss I xuất phát từ x₀ + Gauss II xuất phát từ x₁)/2.

Input : số mốc chẵn, 2m + 2 điểm (xᵢ, yᵢ), i = -m, ..., 0, 1, ..., m + 1,
        mốc cách đều xᵢ = x₀ + i·h;  x₀, x₁ là hai mốc chính giữa.
Output: P(x₀ + th),  t = (x - x₀)/h,  viết theo u = t - 1/2.

Bước 1. Lập bảng sai phân D, D[i][j] = Δʲyᵢ:
          với i = -m, ..., m + 1:          D[i][0] := yᵢ
          với j = 1, ..., 2m + 1:
            với i = -m, ..., m + 1 - j:    D[i][j] := D[i+1][j-1] - D[i][j-1]
Bước 2. Tính hệ số, với i = 0, 1, ..., m:
            c₂ᵢ   := (Δ²ⁱy₋ᵢ + Δ²ⁱy₋ᵢ₊₁) / (2·(2i)!)        (bậc chẵn: lấy trung bình)
            c₂ᵢ₊₁ := Δ²ⁱ⁺¹y₋ᵢ / (2i+1)!                    (bậc lẻ)
Bước 3. Đặt s = u². Lập bảng tích:
          V₀ := 1;    Vᵢ(s) := Vᵢ₋₁(s)·(s - (i - 1/2)²),   i = 1, ..., m
Bước 4. Phần bậc chẵn: A(s) := c₀V₀ + c₂V₁(s) + ... + c₂ₘVₘ(s)
        Phần bậc lẻ  : B(s) := c₁V₀ + c₃V₁(s) + ... + c₂ₘ₊₁Vₘ(s)
Bước 5. P(x₀ + th) := A(u²) + u·B(u²),   u = t - 1/2."""

TT_TT = {"g1": TT_G1, "g2": TT_G2, "st": TT_ST, "be": TT_BE}


def sai_phan_tien(y, c):
    """D[(j, i)] = Delta^j y_i, chỉ số i tính từ mốc trung tâm c."""
    n = len(y) - 1
    D = {(0, i - c): y[i] for i in range(n + 1)}
    for j in range(1, n + 1):
        for i in range(-c, n - j - c + 1):
            D[j, i] = D[j - 1, i + 1] - D[j - 1, i]
    return D


def ten_sp(j, i):
    return ("y" if j == 0 else "Δy" if j == 1 else f"Δ{mu(j)}y") + cs(i)


def tam_cua(loai, N):
    """Vị trí mốc x₀ trong N mốc (đếm từ 0)."""
    return N // 2 if loai == "g2" else (N - 1) // 2


def he_so_tt(loai, D, n):
    """Trả về danh sách (k, các sai phân được dùng, giá trị, hệ số)."""
    kq = []
    for k in range(n + 1):
        if loai == "g1":
            o = [(k, -(k // 2))]
        elif loai == "g2":
            o = [(k, -((k + 1) // 2))]
        elif loai == "st":
            o = [(k, -(k // 2)), (k, -((k + 1) // 2))] if k % 2 else [(k, -(k // 2))]
        else:
            o = [(k, -(k // 2))] if k % 2 else [(k, -(k // 2)), (k, -(k // 2) + 1)]
        v = sum(D[p] for p in o) / len(o)
        kq.append((k, o, v, v / math.factorial(k)))
    return kq


def nghiem_gauss(loai, n):
    dau = 1 if loai == "g1" else -1
    return [Fraction(dau * (k + 1) // 2 if k % 2 else -dau * (k // 2)) for k in range(n)]


def nhan_da_thuc(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def ghep(A, B, n):
    """Hệ số của A(z²) + z·B(z²), bậc cao trước, tổng bậc n."""
    p = [Fraction(0)] * (n + 1)
    for i, a in enumerate(reversed(A)):
        if a or 2 * i <= n:
            p[n - 2 * i] += a
    for i, b in enumerate(reversed(B)):
        p[n - 2 * i - 1] += b
    return p


def lap_trung_tam(loai, y):
    """Lập đa thức. Biến là t (Gauss, Stirling) hoặc u = t - 1/2 (Bessel)."""
    n = len(y) - 1
    c = tam_cua(loai, n + 1)
    D = sai_phan_tien(y, c)
    hs = he_so_tt(loai, D, n)
    a = [v[3] for v in hs]
    r = dict(n=n, c=c, D=D, hs=hs, a=a)
    if loai in ("g1", "g2"):
        r["nghiem"] = nghiem_gauss(loai, n)
        r["tich"] = bang_tich(r["nghiem"])
        r["p"] = ve_chinh_tac(a, r["tich"])
    elif loai == "st":
        m = n // 2
        r["nghiem"] = [Fraction(i * i) for i in range(1, m)]
        r["tich"] = bang_tich(r["nghiem"])
        r["B"] = ve_chinh_tac([a[2 * i + 1] for i in range(m)], r["tich"])
        r["E"] = ve_chinh_tac([a[2 * i + 2] for i in range(m)], r["tich"])
        r["A"] = r["E"] + [a[0]]
        r["p"] = ghep(r["A"], r["B"], n)
    else:
        m = (n - 1) // 2
        r["nghiem"] = [Fraction(2 * i - 1, 2) ** 2 for i in range(1, m + 1)]
        r["tich"] = bang_tich(r["nghiem"])
        r["A"] = ve_chinh_tac([a[2 * i] for i in range(m + 1)], r["tich"])
        r["B"] = ve_chinh_tac([a[2 * i + 1] for i in range(m + 1)], r["tich"])
        r["p"] = ghep(r["A"], r["B"], n)
    return r


def dang_stirling(a):
    """Viết từng số hạng của Stirling theo t."""
    nt = []
    for k in range(len(a)):
        i = (k - 1) // 2 if k else 0
        dau = "" if k == 0 else "t" if k % 2 else "t²"
        nt.append(dau + "".join(f"(t² - {j * j})" for j in range(1, i + 1)))
    return _ghep_so_hang(a, nt)


def dang_bessel(a, theo_u=False):
    nt = []
    for k in range(len(a)):
        i = k // 2
        if theo_u:
            s = "".join(f"(u² - {chinh_xac(Fraction(2 * j - 1, 2) ** 2)})" for j in range(1, i + 1))
            nt.append(("u" if k % 2 else "") + s)
        else:
            s = ""
            for j in range(1, i + 1):
                s += "t(t - 1)" if j == 1 else f"(t + {j - 1})(t - {j})"
            nt.append(s + ("(t - 0.5)" if k % 2 else ""))
    return _ghep_so_hang(a, nt)


def _ghep_so_hang(a, nt):
    dong = []
    for k, (v, s) in enumerate(zip(a, nt)):
        t = so(abs(v))
        if s and "·" in t:
            t = f"({t})"
        dau = ("-" if v < 0 else "") if k == 0 else ("- " if v < 0 else "+ ")
        dong.append(dau + t + ("·" if s else "") + s)
    return ("\n" + " " * 8).join(dong)


def ky_hieu_tt(o, loai, trich, co_diem):
    o.muc("I. KÍ HIỆU VÀ CÔNG THỨC")
    o()
    if loai == "be":
        o("  x₀, x₁       : hai mốc chính giữa; các mốc khác đánh số ..., x₋₁, x₀, x₁, x₂, ...")
    else:
        o("  x₀           : mốc trung tâm; các mốc khác đánh số ..., x₋₂, x₋₁, x₀, x₁, x₂, ...")
    o("  yᵢ           : giá trị hàm tại mốc, yᵢ = f(xᵢ)")
    o("  h            : khoảng cách giữa hai mốc liên tiếp, xᵢ = x₀ + i·h")
    o("  t            : biến mới, t = (x - x₀)/h")
    if loai == "be":
        o("  u            : u = t - 1/2 (tính từ điểm chính giữa x₀ và x₁)")
    o("  Δᵏyᵢ         : sai phân tiến cấp k, Δyᵢ = yᵢ₊₁ - yᵢ,  Δᵏyᵢ = Δᵏ⁻¹yᵢ₊₁ - Δᵏ⁻¹yᵢ")
    o("  n            : bậc tối đa của đa thức nội suy (có n + 1 mốc)")
    if co_diem:
        o("  x*           : điểm cần tính gần đúng (đề bài kí hiệu x̄)")
    if trich:
        o("  k            : số điểm trích từ bảng dữ liệu, khi đó n = k - 1")
    o()
    g1 = ["P(x₀ + th) = y₀ + Δy₀·t + (Δ²y₋₁/2!)·t(t - 1) + (Δ³y₋₁/3!)·(t + 1)t(t - 1)",
          "             + (Δ⁴y₋₂/4!)·(t + 1)t(t - 1)(t - 2) + ..."]
    g2 = ["P(x₀ + th) = y₀ + Δy₋₁·t + (Δ²y₋₁/2!)·(t + 1)t + (Δ³y₋₂/3!)·(t + 1)t(t - 1)",
          "             + (Δ⁴y₋₂/4!)·(t + 2)(t + 1)t(t - 1) + ..."]
    if loai == "g1":
        o("  Công thức Gauss I (xuất phát từ x₀, kết nạp mốc bên PHẢI trước):")
        o("      x₀ → x₁ → x₋₁ → x₂ → x₋₂ → ...")
        for s in g1:
            o("      " + s)
    elif loai == "g2":
        o("  Công thức Gauss II (xuất phát từ x₀, kết nạp mốc bên TRÁI trước):")
        o("      x₀ → x₋₁ → x₁ → x₋₂ → x₂ → ...")
        for s in g2:
            o("      " + s)
    elif loai == "st":
        o("  Công thức Stirling = (Gauss I + Gauss II)/2, số mốc LẺ:")
        o("      P(x₀ + th) = y₀ + [(Δy₀ + Δy₋₁)/2]·t + (Δ²y₋₁/2!)·t²")
        o("                   + [(Δ³y₋₁ + Δ³y₋₂)/(2·3!)]·t(t² - 1) + (Δ⁴y₋₂/4!)·t²(t² - 1)")
        o("                   + [(Δ⁵y₋₂ + Δ⁵y₋₃)/(2·5!)]·t(t² - 1)(t² - 4) + ...")
    else:
        o("  Công thức Bessel = (Gauss I từ x₀ + Gauss II từ x₁)/2, số mốc CHẴN:")
        o("      P(x₀ + th) = (y₀ + y₁)/2 + Δy₀·(t - 1/2) + [(Δ²y₋₁ + Δ²y₀)/(2·2!)]·t(t - 1)")
        o("                   + (Δ³y₋₁/3!)·t(t - 1)(t - 1/2)")
        o("                   + [(Δ⁴y₋₂ + Δ⁴y₋₁)/(2·4!)]·(t + 1)t(t - 1)(t - 2) + ...")
        o("      (Số hạng bậc nhất: [tΔy₀ + (t - 1)Δy₀]/2 = Δy₀·(t - 1/2), không còn chia 2;")
        o("       số hạng bậc 3, 5, ... cũng vậy.)")
        o("      Đặt u = t - 1/2 thì t(t - 1) = u² - 1/4,  (t + 1)(t - 2) = u² - 9/4, ...")
    if co_diem:
        o()
        b = "u" if loai == "be" else "t"
        o(f"  Tính gần đúng:  f(x*) ≈ P(x*),   f⁽ᵐ⁾(x*) ≈ (1/hᵐ)·dᵐP/d{b}ᵐ tại {b}*")


def giai_trung_tam(o, ten, X, Y, loai, k, ds_xs, cap, co_tt):
    trich = k < len(X)
    vt = trich_xuat(X, ds_xs[0], k)[0] if trich else 0
    x, y = X[vt:vt + k], Y[vt:vt + k]
    h = buoc_cach_deu(x)
    R = lap_trung_tam(loai, y)
    n, c, D, hs, a, p = (R[v] for v in ("n", "c", "D", "hs", "a", "p"))
    bien = "u" if loai == "be" else "t"
    x0 = x[c]
    o("═" * 78)
    o(f"{ten.upper()}: ĐA THỨC NỘI SUY {TEN_TT[loai]} (MỐC CÁCH ĐỀU)")
    o("═" * 78)
    o()
    o("Cho bảng dữ liệu:")
    o()
    o(bang_du_lieu(X, Y))
    if ds_xs:
        o()
        o("Yêu cầu: " + (f"trích {k} điểm phù hợp, " if trich else "") + "lập đa thức nội suy "
          + TEN_TT[loai].title().replace("Ii", "II") + ", tính "
          + ", ".join([ten_dh(0)] + [ten_dh(m) for m in cap])
          + " tại x* = " + ", ".join(chinh_xac(v) for v in ds_xs))
    ky_hieu_tt(o, loai, trich, bool(ds_xs))
    if co_tt:
        o.muc("II. THUẬT TOÁN")
        ds = [TT_TRICH_CD if buoc_cach_deu(X) is not None else TT_TRICH_BK] if trich else []
        in_thuat_toan(o, ds + [TT_TT[loai]] + ([TT_HOOCNE] if ds_xs else []))
    o.muc(f"{'III' if co_tt else 'II'}. LỜI GIẢI CHI TIẾT")
    b = 1
    if trich:
        in_trich(o, X, Y, ds_xs[0], k, c)
        b = 2

    # --- chọn mốc trung tâm, bảng sai phân
    o.y(f"Bước {b}. Chọn mốc trung tâm và lập bảng sai phân")
    if loai == "be":
        o(f"  Có {n + 1} mốc (số chẵn), cách đều h = {so(h)}. Hai mốc chính giữa: "
          f"x₀ = {chinh_xac(x0)}, x₁ = {chinh_xac(x[c + 1])}.")
    elif n % 2 == 0:
        o(f"  Có {n + 1} mốc (số lẻ), cách đều h = {so(h)}. Mốc chính giữa: x₀ = {chinh_xac(x0)}.")
    else:
        o(f"  Có {n + 1} mốc, cách đều h = {so(h)}. Số mốc chẵn nên lấy mốc giữa bên "
          f"{'trái' if loai == 'g1' else 'phải'} làm gốc: x₀ = {chinh_xac(x0)}.")
    o("  Trong bảng, ô ở hàng i, cột Δʲy là Δʲyᵢ = (ô bên trái, hàng DƯỚI) - (ô bên trái).")
    if n >= 1:
        i = 0 if (1, 0) in D else -1
        o(f"  Ví dụ: Δy{cs(i)} = y{cs(i + 1)} - y{cs(i)} = {chinh_xac(D[0, i + 1])} - "
          f"{ngoac(D[0, i])} = {so(D[1, i])}")
    if (2, -1) in D:
        o(f"         Δ²y₋₁ = Δy₀ - Δy₋₁ = {so(D[1, 0])} - {ngoac(D[1, -1], so)} = {so(D[2, -1])}")
    o()
    dung = {q for v in hs for q in v[1]}

    def o_bang(j, i):
        if (j, i) not in D:
            return ""
        v = chinh_xac(D[0, i]) if j == 0 else so(D[j, i])
        return f"[{v}]" if (j, i) in dung else v
    o(bang(["i", "xᵢ"] + ["yᵢ", "Δyᵢ"][:n + 1] + [f"Δ{mu(j)}yᵢ" for j in range(2, n + 1)],
           [[i, chinh_xac(x[i + c])] + [o_bang(j, i) for j in range(n + 1)]
            for i in range(-c, n - c + 1)], cot_dau=2))
    o()
    o("  Các số trong ngoặc vuông [ ] là các sai phân dùng trong công thức.")

    # --- hệ số, viết đa thức
    b += 1
    kh = "a" if loai in ("g1", "g2") else "c"
    o.y(f"Bước {b}. Tính hệ số và viết đa thức nội suy {TEN_TT[loai].title().replace('Ii', 'II')}")
    o(f"  Đặt t = (x - x₀)/h = (x - {ngoac(x0)})/{so(h)}.")
    o()
    hang = []
    for kk, od, v, hh in hs:
        t = ten_sp(*od[0]) if len(od) == 1 else f"({ten_sp(*od[0])} + {ten_sp(*od[1])})/2"
        hang.append([kk, t, so(v), math.factorial(kk), so(hh)])
    o(bang(["k", "sai phân dùng", "giá trị", "k!", f"{kh}ₖ = giá trị/k!"], hang))
    o()
    o(f"  P{cs(n)}(x₀ + th) =")
    if loai in ("g1", "g2"):
        o(" " * 8 + dang_newton(a, R["nghiem"], "t"))
    elif loai == "st":
        o(" " * 8 + dang_stirling(a))
    else:
        o(" " * 8 + dang_bessel(a))
        o()
        o("  Đặt u = t - 0.5:")
        o(" " * 8 + dang_bessel(a, True))

    # --- bảng tích, dạng chính tắc
    b += 1
    o.y(f"Bước {b}. Lập bảng tích và rút gọn về dạng chính tắc")
    tich, ng = R["tich"], R["nghiem"]
    if loai in ("g1", "g2"):
        o("  w₀ = 1, mỗi hàng bằng hàng trên nhân với nhân tử ghi ở cột 2. Cột cuối là aₖ:")
        o()
        td = ["k", "nhân với"] + [_luy_thua("t", j) for j in range(n, -1, -1)] + ["aₖ"]
        o(bang(td, [[j, "" if j == 0 else nhan_tu([ng[j - 1]], "t")] + ["0"] * (n - j)
                    + [so(v) for v in tich[j]] + [so(a[j])] for j in range(n + 1)], cot_dau=2))
        o()
        o("  Nhân mỗi hàng với aₖ rồi cộng theo cột:")
        o()
    else:
        M = len(ng)
        w = "W" if loai == "st" else "V"
        s = "t²" if loai == "st" else "u²"
        i_le = [2 * j + 1 for j in range(M + 1)]
        i_ch = [2 * j + 2 if loai == "st" else 2 * j for j in range(M + 1)]
        o(f"  Đặt s = {s}. {w}₀ = 1, mỗi hàng bằng hàng trên nhân với nhân tử ghi ở cột 2.")
        o("  Hai cột cuối là hệ số nhân cho phần bậc lẻ và phần bậc chẵn:")
        o()
        td = ["j", "nhân với"] + [_luy_thua("s", j) for j in range(M, -1, -1)] + ["bậc lẻ", "bậc chẵn"]
        o(bang(td, [[j, "" if j == 0 else nhan_tu([ng[j - 1]], "s")] + ["0"] * (M - j)
                    + [so(v) for v in tich[j]]
                    + [f"c{cs(i_le[j])} = {so(a[i_le[j]])}", f"c{cs(i_ch[j])} = {so(a[i_ch[j]])}"]
                    for j in range(M + 1)], cot_dau=2))
        o()
        o("  Nhân mỗi hàng với hệ số rồi cộng theo cột:")
        o()
        o("  Phần bậc lẻ  : B(s) = " + da_thuc(R["B"], "s", thut=" " * 24))
        if loai == "st":
            o("  Phần bậc chẵn: A(s) = c₀ + s·[c₂W₀ + c₄W₁ + ...]")
        o(("                      = " if loai == "st" else "  Phần bậc chẵn: A(s) = ")
          + da_thuc(R["A"], "s", thut=" " * 24))
        o()
        o(f"  P = A({s}) + {bien}·B({s}), do đó:")
        o()
    o(f"  P{cs(n)}({bien}) = " + da_thuc(p, bien))
    doi = f"t = (x - {ngoac(x0)})/{so(h)}" + (", u = t - 0.5" if loai == "be" else "")
    o(f"  với {doi}.")

    # --- tính giá trị
    kq = []
    T = bang_ty_sai_phan(x, y)
    ty = [T[i][i] for i in range(n + 1)]
    for xs in ds_xs:
        b += 1
        ts = (xs - x0) / h
        z = ts - Fraction(1, 2) if loai == "be" else ts
        dong = [f"  t* = (x* - x₀)/h = ({chinh_xac(xs)} - {ngoac(x0)})/{so(h)} = {so(ts)}"]
        if loai == "be":
            dong.append(f"  u* = t* - 0.5 = {so(z)}")
        if abs(z) > 1 and min(x) <= xs <= max(x):
            dong.append("  Nhận xét: x* không nằm sát giữa bảng nên sai số lớn hơn so với khi x* ở giữa.")
        kq.append((xs, in_tinh(o, p, None, None, x, y, xs, cap, False, True, h, b,
                               tam=dict(bien=bien, c=z, dong=dong,
                                        thu=tinh_newton(ty, x[:-1], xs)))))
    ket_luan(o, n, p, x, h, False, True, kq, tam=(bien, doi))
    return kq


def _luy_thua(bien, j):
    return "1" if j == 0 else bien if j == 1 else bien + mu(j)


# ======================================================================
# PHẦN 6. ĐỌC DỮ LIỆU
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
    """Đọc .xlsx bằng thư viện chuẩn. Trả về {tên sheet: {(hàng, cột): số}}."""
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
            o = {}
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
                    continue
                o[(int(m.group(2)) - 1, cot_so(m.group(1)))] = gt
            kq[sh.get("name")] = o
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


def tu_do(o):
    """Tự tìm hai cột (hoặc hai hàng) x, y nằm cạnh nhau, có nhiều cặp số nhất."""
    tot = (0, None, None)
    for c in sorted({j for _, j in o}):
        so_cap = len(cap_doc(o, c, c + 1)[0])
        if so_cap > tot[0]:
            tot = (so_cap, "cot", c)
    for r in sorted({i for i, _ in o}):
        so_cap = len(cap_ngang(o, r, r + 1)[0])
        if so_cap > tot[0]:
            tot = (so_cap, "hang", r)
    return tot


def chuan_hoa(cap):
    """Sắp tăng dần theo x, báo lỗi nếu trùng mốc."""
    cap = sorted(cap)
    kq = []
    for a, b in cap:
        if kq and kq[-1][0] == a:
            if kq[-1][1] == b:
                continue
            raise ValueError(f"mốc x = {chinh_xac(a)} xuất hiện 2 lần với y khác nhau")
        kq.append((a, b))
    if len(kq) < 2:
        raise ValueError("cần ít nhất 2 điểm")
    return [a for a, _ in kq], [b for _, b in kq]


THU_MUC = os.path.dirname(os.path.abspath(__file__))


def tim_file():
    """Tìm file dữ liệu ở thư mục chứa noi_suy.py, thư mục đang chạy và Downloads."""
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


def nhap_file():
    ds = tim_file()
    if ds:
        print("\n   Các file dữ liệu tìm thấy (mỗi thư mục, file mới nhất ở trên):")
        for i, f in enumerate(ds, 1):
            print(f"     {i}. {os.path.basename(f)}    [{os.path.basename(os.path.dirname(f))}]")
    else:
        print("\n   Không thấy file .xlsx hay .csv nào cạnh noi_suy.py hoặc trong Downloads.")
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
            return doc_csv(s) if s.lower().endswith((".csv", ".txt")) else doc_xlsx(s)
        except (zipfile.BadZipFile, KeyError, ET.ParseError):
            raise ValueError("không đọc được file, hãy Save As lại thành .xlsx")
    while True:
        tep = hoi("   File: ", None, mo)
        co = [t for t, o in tep.items() if tu_do(o)[0] >= 2]
        if co:
            break
        print("   >> File không có 2 cột (hoặc 2 hàng) số nào nằm cạnh nhau. Chọn file khác.")
    sheet = co[0]
    if len(co) > 1:
        print("\n   File có nhiều sheet:")
        for i, t in enumerate(co, 1):
            print(f"     {i}. {t}")
        sheet = co[int(chon("   Chọn sheet (Enter = 1): ",
                            [str(i) for i in range(1, len(co) + 1)], "1")) - 1]
    o = tep[sheet]
    _, huong, c = tu_do(o)
    if huong == "cot":
        cap, vt = cap_doc(o, c, c + 1)
        mo_ta = f"cột {ten_cot(c)} là x, cột {ten_cot(c + 1)} là y, hàng {vt[0] + 1} đến {vt[-1] + 1}"
    else:
        cap, vt = cap_ngang(o, c, c + 1)
        mo_ta = f"hàng {c + 1} là x, hàng {c + 2} là y, cột {ten_cot(vt[0])} đến {ten_cot(vt[-1])}"
    while True:
        print(f"\n   Đã đọc {len(cap)} điểm: {mo_ta}.")
        for a, b in cap[:3]:
            print(f"       x = {chinh_xac(a):<12} y = {chinh_xac(b)}")
        if len(cap) > 3:
            print("       ...")
            print(f"       x = {chinh_xac(cap[-1][0]):<12} y = {chinh_xac(cap[-1][1])}")

        def doi(s):
            t = s.upper().replace(",", " ").split()
            if len(t) != 2:
                raise ValueError("nhập 2 cột, ví dụ: A B, hoặc 2 hàng, ví dụ: 1 2")
            if all(u.isalpha() for u in t):
                cp, v = cap_doc(o, cot_so(t[0]), cot_so(t[1]))
                mt = f"cột {t[0]} là x, cột {t[1]} là y"
            elif all(u.isdigit() for u in t):
                cp, v = cap_ngang(o, int(t[0]) - 1, int(t[1]) - 1)
                mt = f"hàng {t[0]} là x, hàng {t[1]} là y"
            else:
                raise ValueError("ví dụ: A B hoặc 1 2")
            if len(cp) < 2:
                raise ValueError("chỗ đó không có đủ số")
            return cp, mt
        r = hoi("   Đúng thì Enter; sai thì nhập cột x và cột y (vd: A B) hoặc hàng (vd: 1 2): ",
                "ok", doi)
        if r == "ok":
            try:
                return chuan_hoa(cap)
            except ValueError as e:
                print(f"   >> Lỗi dữ liệu: {e}. Hãy chọn cột khác.")
                continue
        cap, mo_ta = r


def nhap_tay():
    print("\n   Nhập các số cách nhau bởi dấu cách, ví dụ: 1.2 1.5 1.7")
    while True:
        x = hoi("   x: ", None, tach_so)
        y = hoi("   y: ", None, tach_so)
        if len(x) != len(y):
            print(f"   >> x có {len(x)} số nhưng y có {len(y)} số. Nhập lại.")
            continue
        try:
            return chuan_hoa(list(zip(x, y)))
        except ValueError as e:
            print(f"   >> {e}. Nhập lại.")


def nhap_du_lieu():
    print("\n   Dữ liệu:  1. Nhập tay    2. File Excel / CSV")
    return nhap_file() if chon("   Chọn (Enter = 1): ", ["1", "2"], "1") == "2" else nhap_tay()


def hoi_xs(X, mac_dinh=None, mot=False):
    """Hỏi x*, cảnh báo nếu nằm ngoài bảng dữ liệu (hay gặp khi đề in nhầm)."""
    def doi(s):
        r = tach_so(s)
        if mot and len(r) != 1:
            raise ValueError("khi trích điểm chỉ nhập 1 giá trị x*")
        return r
    while True:
        r = hoi("   Điểm cần tính x*" + (": " if mac_dinh is None else " (Enter = chỉ tìm đa thức): "),
                mac_dinh, doi)
        ngoai = [v for v in r if not min(X) <= v <= max(X)]
        if not ngoai:
            return r
        print(f"   >> CHÚ Ý: x* = {', '.join(chinh_xac(v) for v in ngoai)} nằm NGOÀI bảng "
              f"[{chinh_xac(min(X))}; {chinh_xac(max(X))}].")
        print("      Kiểm tra lại đề: tính ở xa bảng thì kết quả không đáng tin.")
        if co_khong("      Vẫn dùng giá trị này?"):
            return r


def nhap_cap():
    def doi(s):
        r = sorted({int(v) for v in s.replace(",", " ").split()} - {0})
        if any(v < 0 for v in r):
            raise ValueError("cấp đạo hàm là số nguyên dương")
        return r
    return hoi("   Cần tính đạo hàm cấp mấy? (vd: 3, hoặc 1 2; Enter = không tính): ", [], doi)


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


def bai_noi_suy():
    ten = hoi("\n   Tên bài (vd: Câu 8; Enter = Bài làm): ", "Bài làm")
    X, Y = nhap_du_lieu()
    k = None
    print(f"\n   Bảng có {len(X)} điểm.")

    def doi_k(s):
        v = int(s)
        if not 2 <= v <= len(X):
            raise ValueError(f"k từ 2 đến {len(X)}")
        return v
    if len(X) > 15:
        k = hoi("   Đề yêu cầu trích bao nhiêu điểm k? (vd: 9): ", None, doi_k)
    else:
        k = hoi("   Trích bao nhiêu điểm k? (Enter = dùng tất cả): ", len(X), doi_k)
    trich = k < len(X)
    ds_xs = hoi_xs(X, None if trich else [], trich)
    cap = nhap_cap() if ds_xs else []

    m = trich_xuat(X, ds_xs[0], k)[0] if trich else 0
    x = X[m:m + k]
    goi_y = "2" if ds_xs and ds_xs[0] > (x[0] + x[-1]) / 2 else "1"
    print("\n   Dạng đa thức:  1. Newton tiến    2. Newton lùi")
    if ds_xs:
        print("   (đề không nói rõ thì x* gần đầu bảng dùng tiến, gần cuối bảng dùng lùi)")
    lui = chon(f"   Chọn (Enter = {goi_y}): ", ["1", "2"], goi_y) == "2"
    kieu = "auto"
    if buoc_cach_deu(x) is not None:
        print("\n   Các mốc CÁCH ĐỀU. Công thức:  1. Sai phân (mốc cách đều)    "
              "2. Tỷ sai phân (mốc bất kỳ)")
        kieu = "deu" if chon("   Chọn (Enter = 1): ", ["1", "2"], "1") == "1" else "bk"
    else:
        print("\n   Các mốc KHÔNG cách đều nên dùng tỷ sai phân.")
    nhap_so_le(Y)
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    giai(o, ten, X, Y, lui, kieu, k, ds_xs, cap, tt)
    print("\n>>> Đã lưu lời giải vào:", o.luu(ten))


def bai_trung_tam():
    ten = hoi("\n   Tên bài (vd: Câu 13; Enter = Bài làm): ", "Bài làm")
    X, Y = nhap_du_lieu()
    N = len(X)
    print(f"\n   Bảng có {N} điểm.")
    print("\n   Công thức:  1. Gauss I    2. Gauss II    3. Stirling (số mốc lẻ)    "
          "4. Bessel (số mốc chẵn)")
    md = "3" if N % 2 or N > 15 else "4"
    loai = {"1": "g1", "2": "g2", "3": "st", "4": "be"}[
        chon(f"   Chọn (Enter = {md}): ", ["1", "2", "3", "4"], md)]
    le = loai != "be"
    chu = "lẻ" if le else "chẵn"

    def dung(k):
        return (k % 2 == 1) == le

    def doi_k(s):
        v = int(s)
        nho = 3 if le else 2
        if not nho <= v <= N:
            raise ValueError(f"k từ {nho} đến {N}")
        if not dung(v):
            raise ValueError(f"công thức {TEN_TT[loai].title().replace('Ii', 'II')} cần số mốc {chu}")
        return v
    if N < 3:
        print("   >> Cần ít nhất 3 điểm.")
        return
    if N > 15:
        k = hoi(f"   Đề yêu cầu trích bao nhiêu điểm k? (số {chu}): ", None, doi_k)
    elif dung(N):
        k = hoi("   Trích bao nhiêu điểm k? (Enter = dùng tất cả): ", N, doi_k)
    else:
        print(f"   >> Công thức này cần số mốc {chu}, bảng có {N} mốc nên phải bớt điểm.")
        k = hoi(f"   Trích bao nhiêu điểm k? (Enter = {N - 1}): ", N - 1, doi_k)
    trich = k < N
    ds_xs = hoi_xs(X, None if trich else [], trich)
    vt = trich_xuat(X, ds_xs[0], k)[0] if trich else 0
    if buoc_cach_deu(X[vt:vt + k]) is None:
        print("   >> Các mốc KHÔNG cách đều nên không dùng được công thức nội suy trung tâm.")
        print("      Hãy dùng mục 1 (Newton, mốc bất kỳ).")
        return
    cap = nhap_cap() if ds_xs else []
    nhap_so_le(Y)
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    giai_trung_tam(o, ten, X, Y, loai, k, ds_xs, cap, tt)
    print("\n>>> Đã lưu lời giải vào:", o.luu(ten))


def bai_them_moc():
    ten = hoi("\n   Tên bài (Enter = Bài làm): ", "Bài làm")
    print("   Nhập bảng dữ liệu BAN ĐẦU:")
    X, Y = nhap_du_lieu()
    print("\n   Nhập các mốc MỚI:")
    while True:
        xm = hoi("   x mới: ", None, tach_so)
        ym = hoi("   y mới: ", None, tach_so)
        if len(xm) != len(ym):
            print("   >> Số lượng x và y không bằng nhau. Nhập lại.")
        elif len(set(X + xm)) != len(X) + len(xm):
            print("   >> Mốc mới trùng với mốc đã có. Nhập lại.")
        else:
            break
    ds_xs = hoi_xs(X + xm, [])
    cap = nhap_cap() if ds_xs else []
    nhap_so_le(Y + ym)
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    giai_them_moc(o, ten, X, Y, list(zip(xm, ym)), ds_xs, cap, tt)
    print("\n>>> Đã lưu lời giải vào:", o.luu(ten))


def bai_thuat_toan():
    ds = [("Newton TIẾN, mốc bất kỳ và mốc cách đều", [TT_TIEN_BK, TT_TIEN_CD]),
          ("Newton LÙI, mốc bất kỳ và mốc cách đều", [TT_LUI_BK, TT_LUI_CD]),
          ("Trích xuất k điểm nội suy phù hợp (cách đều, bất kỳ)", [TT_TRICH_CD, TT_TRICH_BK]),
          ("Tính giá trị và đạo hàm (Hoocne)", [TT_HOOCNE]),
          ("Thêm mốc nội suy", [TT_THEM]),
          ("Gauss I", [TT_G1]), ("Gauss II", [TT_G2]),
          ("Stirling", [TT_ST]), ("Bessel", [TT_BE])]
    print()
    for i, (t, _) in enumerate(ds, 1):
        print(f"     {i}. {t}")
    print(f"     {len(ds) + 1}. Tất cả")

    def doi(s):
        r = [int(v) for v in s.replace(",", " ").split()]
        if any(not 1 <= v <= len(ds) + 1 for v in r):
            raise ValueError(f"từ 1 đến {len(ds) + 1}")
        return r
    r = hoi("   Chọn (vd: 1 2; Enter = tất cả): ", [len(ds) + 1], doi)
    if len(ds) + 1 in r:
        r = range(1, len(ds) + 1)
    ten = hoi("   Tên bài (vd: Câu 10; Enter = Thuật toán): ", "Thuật toán")
    o = BaiLam()
    print("\n")
    o("═" * 78)
    o(ten.upper() + ": THUẬT TOÁN NỘI SUY")
    o("═" * 78)
    in_thuat_toan(o, [t for i in r for t in ds[i - 1][1]])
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
            print("  NỘI SUY NEWTON VÀ NỘI SUY TRUNG TÂM")
            print("=" * 60)
            print("  1. Giải bài nội suy Newton (tiến/lùi, trích k điểm, đạo hàm)")
            print("  2. Bài thêm mốc nội suy")
            print("  3. Viết thuật toán (câu lý thuyết)")
            print("  4. Nội suy trung tâm: Gauss I, Gauss II, Stirling, Bessel")
            print("  0. Thoát")
            c = chon("  Chọn (Enter = 1): ", ["0", "1", "2", "3", "4"], "1")
            if c == "0":
                break
            {"1": bai_noi_suy, "2": bai_them_moc, "3": bai_thuat_toan, "4": bai_trung_tam}[c]()
    except (Thoat, KeyboardInterrupt):
        print("\nĐã thoát.")


if __name__ == "__main__":
    main()
