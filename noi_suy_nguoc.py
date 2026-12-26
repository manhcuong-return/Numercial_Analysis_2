# -*- coding: utf-8 -*-
"""
NỘI SUY NGƯỢC - giải phương trình f(x) = ȳ khi f cho bằng bảng số
=================================================================
Cách chạy:   python noi_suy_nguoc.py
Không cần cài thêm thư viện, không cần file nào khác. Đọc được .xlsx và .csv.

Làm được các dạng:
  1. Giải f(x) = ȳ bằng phương pháp hàm ngược
  2. Giải f(x) = ȳ bằng phương pháp lặp (Newton tiến hoặc Newton lùi)
  3. Tìm khoảng cách ly nghiệm, khoảng đơn điệu từ bảng dữ liệu
  4. Viết thuật toán (dạng câu hỏi lý thuyết)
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
# PHẦN 1. CÁC THUẬT TOÁN CƠ SỞ (tính bằng phân số chính xác)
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


# ======================================================================
# PHẦN 2. THUẬT TOÁN NỘI SUY NGƯỢC
# ======================================================================


def khoang_cach_ly(y, yb):
    """Trả về (các chỉ số k có nghiệm trong (x_k, x_k+1), các chỉ số i có y_i = yb)."""
    z = [v - yb for v in y]
    dung = [i for i, v in enumerate(z) if v == 0]
    ly = [i for i in range(len(z) - 1) if z[i] * z[i + 1] < 0]
    return ly, dung


def khoang_don_dieu(y):
    """Danh sách (a, b, dấu): dãy y đơn điệu từ mốc a đến mốc b; dấu 1 tăng, -1 giảm, 0 không đổi."""
    def dau(i):
        d = y[i + 1] - y[i]
        return (d > 0) - (d < 0)
    kq, a, s = [], 0, dau(0)
    for i in range(1, len(y) - 1):
        if dau(i) != s:
            kq.append((a, i, s))
            a, s = i, dau(i)
    kq.append((a, len(y) - 1, s))
    return kq


def chon_moc(y, k, a, b, sm, yb):
    """Chọn sm mốc liên tiếp trong [a, b] bao quanh khoảng cách ly (k, k+1)."""
    sm = min(sm, b - a + 1)
    if sm % 2 == 0:
        m = k - sm // 2 + 1
    else:
        g = k if abs(yb - y[k]) <= abs(yb - y[k + 1]) else k + 1
        m = g - (sm - 1) // 2
    m = max(a, min(m, b - sm + 1))
    return list(range(m, m + sm))


def bo_cuc_tri(k, a, b, N):
    """Bỏ mốc cực trị ở hai đầu khoảng đơn điệu [a, b] nếu vẫn còn ít nhất 4 mốc.
    Tại cực trị f' = 0 nên hàm ngược có đạo hàm vô hạn, nội suy qua đó rất kém."""
    if 0 < a < k and b - a >= 4:
        a += 1
    if k + 1 < b < N and b - a >= 4:
        b -= 1
    return a, b


def ham_nguoc(x, y, yb):
    """Nội suy x theo y. Trả về y, x (sắp tăng theo y), bảng, hệ số, các số hạng, kết quả."""
    cap = sorted(zip(y, x))
    v, u = [c[0] for c in cap], [c[1] for c in cap]
    T = bang_ty_sai_phan(v, u)
    a = [T[i][i] for i in range(len(v))]
    tich, dong = Fraction(1), []
    for j, aj in enumerate(a):
        if j:
            tich *= yb - v[j - 1]
        dong.append((j, aj, tich, aj * tich))
    return v, u, T, a, dong, sum(d[3] for d in dong)


def lap_phi(y, yb, lui):
    """Hàm lặp phi(t) từ Newton tiến (lùi). Trả về bảng, sai phân, c, nghiệm, đa thức phi."""
    D = bang_sai_phan(y)
    n = len(y) - 1
    sp = [D[n][j] if lui else D[j][j] for j in range(n + 1)]
    c = [(yb - sp[0]) / sp[1], Fraction(0)]
    c += [-sp[j] / (math.factorial(j) * sp[1]) for j in range(2, n + 1)]
    ng = [Fraction(-j if lui else j) for j in range(n)]
    return D, sp, c, ng, ve_chinh_tac(c, bang_tich(ng))


def gia_tri(p, c):
    v = 0
    for a in p:
        v = v * c + a
    return v


def he_so_co(p, d, c):
    """q = max |phi'(t)| trên [d, c] (lấy lưới 400 điểm)."""
    dp = [float(v) for v in dao_ham(p, 1)]
    d, c = float(d), float(c)
    return max(abs(gia_tri(dp, d + (c - d) * i / 400)) for i in range(401))


def lap(p, t0, h, eps, toi_da=100):
    """Lặp t := phi(t) đến khi |x_j - x_(j-1)| < eps. Trả về (dãy t, có hội tụ không)."""
    def tron(v):
        return Fraction(round(v * 10 ** 18), 10 ** 18)
    ds = [tron(t0)]
    for _ in range(toi_da):
        t = tron(gia_tri(p, ds[-1]))
        ds.append(t)
        if abs(t) > 1000:
            return ds, False
        if abs(t - ds[-2]) * h < eps:
            return ds, True
    return ds, False


def noi_suy_thuan(X, Y, xs, sm=8):
    """Tính f(xs) bằng nội suy thuận với các mốc gần nhất (dùng để kiểm tra)."""
    i = sorted(sorted(range(len(X)), key=lambda j: abs(X[j] - xs))[:min(sm, len(X))])
    x, y = [X[j] for j in i], [Y[j] for j in i]
    T = bang_ty_sai_phan(x, y)
    return tinh_newton([T[j][j] for j in range(len(x))], x[:-1], xs)


def nghi_sot_nghiem(X, Y, yb):
    """Mốc cực trị i mà đỉnh parabol qua 3 mốc vượt qua yb: có thể có 2 nghiệm bị sót."""
    kq = []
    for i in range(1, len(X) - 1):
        d1, d2 = Y[i] - Y[i - 1], Y[i + 1] - Y[i]
        if d1 * d2 >= 0:
            continue
        T = bang_ty_sai_phan(X[i - 1:i + 2], Y[i - 1:i + 2])
        c = T[2][2]
        xd = (X[i - 1] + X[i]) / 2 - T[1][1] / (2 * c)
        yd = Y[i - 1] + T[1][1] * (xd - X[i - 1]) + c * (xd - X[i - 1]) * (xd - X[i])
        du = abs(d2 - d1) / 20                  # nới thêm vì parabol chỉ là gần đúng
        yd = yd - du if d1 < 0 else yd + du
        if (Y[i] - yb) * (yd - yb) < 0:
            kq.append(i)
    return kq


# ======================================================================
# PHẦN 3. ĐỊNH DẠNG SỐ, CÔNG THỨC, BẢNG
# ======================================================================
_TREN = str.maketrans("0123456789-+n", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺ⁿ")
_DUOI = str.maketrans("0123456789-+", "₀₁₂₃₄₅₆₇₈₉₋₊")
SO_LE = 7          # số chữ số thập phân khi in, chương trình sẽ hỏi lại
THU_MUC = os.path.dirname(os.path.abspath(__file__))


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
# PHẦN 4. NỘI DUNG THUẬT TOÁN (viết vào bài thi)
# ======================================================================
TT_LY = """\
THUẬT TOÁN: XÁC ĐỊNH TẤT CẢ CÁC KHOẢNG CÁCH LY CỦA PHƯƠNG TRÌNH f(x) = ȳ

Ý tưởng: f liên tục, nếu f(x) - ȳ đổi dấu giữa hai mốc liên tiếp thì có nghiệm
         nằm giữa hai mốc đó.

Input : N + 1 điểm (xᵢ, yᵢ), i = 0, ..., N,  x₀ < x₁ < ... < x_N;  giá trị ȳ.
Output: L - danh sách khoảng cách ly;  S - danh sách nghiệm trùng với mốc.

Bước 1. L := ∅;  S := ∅;  zᵢ := yᵢ - ȳ,  i = 0, ..., N.
Bước 2. Với i = 0, ..., N:
          nếu zᵢ = 0 thì thêm xᵢ vào S.
Bước 3. Với i = 0, ..., N - 1:
          nếu zᵢ·zᵢ₊₁ < 0 thì thêm (xᵢ, xᵢ₊₁) vào L.
Bước 4. Nếu L = ∅ và S = ∅ thì kết luận không tìm thấy nghiệm từ bảng dữ liệu;
        ngược lại xuất L và S.

Giả thiết: các mốc đủ gần để f đơn điệu giữa hai mốc liên tiếp, khi đó mỗi khoảng
           trong L chứa đúng một nghiệm."""

TT_DD = """\
THUẬT TOÁN: XÁC ĐỊNH CÁC KHOẢNG ĐƠN ĐIỆU CỦA HÀM SỐ TỪ TẬP DỮ LIỆU

Ý tưởng: xét dấu của Δyᵢ = yᵢ₊₁ - yᵢ; dấu còn giữ nguyên thì hàm còn đơn điệu,
         dấu đổi thì kết thúc một khoảng và bắt đầu khoảng mới.

Input : N + 1 điểm (xᵢ, yᵢ), i = 0, ..., N,  x₀ < x₁ < ... < x_N,  N ≥ 1.
Output: M - danh sách các khoảng [x_a, x_b] kèm tính chất (tăng, giảm, không đổi).

Bước 1. M := ∅;  a := 0;  s := sign(y₁ - y₀).
Bước 2. Với i = 1, ..., N - 1:
          s' := sign(yᵢ₊₁ - yᵢ)
          nếu s' ≠ s thì:
            thêm ([x_a, xᵢ], s) vào M;   a := i;   s := s'
Bước 3. Thêm ([x_a, x_N], s) vào M.
Bước 4. Xuất M:  s = 1 là tăng,  s = -1 là giảm,  s = 0 là không đổi."""

TT_HN = """\
THUẬT TOÁN: PHƯƠNG PHÁP HÀM NGƯỢC GIẢI BÀI TOÁN NỘI SUY NGƯỢC

Ý tưởng: trên khoảng f đơn điệu, tồn tại hàm ngược x = f⁻¹(y). Đổi vai trò của x và y,
         lập đa thức nội suy Q(y) ≈ f⁻¹(y) với các mốc (yᵢ, xᵢ), rồi tính x* ≈ Q(ȳ).

Input : N + 1 điểm (xᵢ, yᵢ), x₀ < x₁ < ... < x_N;  giá trị ȳ;  số mốc cần dùng m.
Output: các nghiệm gần đúng x* của phương trình f(x) = ȳ.

Bước 1. Tìm danh sách L các khoảng cách ly và S các nghiệm trùng mốc.
Bước 2. Tìm danh sách M các khoảng đơn điệu.
Bước 3. Với mỗi khoảng (xₖ, xₖ₊₁) trong L:
   3.1. Tìm khoảng đơn điệu [x_a, x_b] trong M chứa (xₖ, xₖ₊₁).
   3.2. Chọn m mốc liên tiếp trong [x_a, x_b] bao quanh (xₖ, xₖ₊₁) (nếu khoảng có
        ít hơn m mốc thì lấy tất cả). Nên tránh mốc cực trị ở hai đầu khoảng, vì gần
        đó f' ≈ 0 nên hàm ngược có đạo hàm rất lớn.
        Sắp xếp theo y tăng dần: (y₀, x₀), ..., (yₙ, xₙ),  n = m - 1.
   3.3. Lập bảng tỷ sai phân theo biến y (mốc yᵢ nói chung không cách đều):
          T[i][0] := xᵢ
          T[i][j] := (T[i][j-1] - T[i-1][j-1]) / (yᵢ - yᵢ₋ⱼ),  1 ≤ j ≤ i ≤ n
          aⱼ := T[j][j]
   3.4. Tính Q(ȳ):
          W := 1;   Q := a₀
          với j = 1, ..., n:   W := W·(ȳ - yⱼ₋₁);   Q := Q + aⱼ·W
   3.5. Xuất nghiệm x* := Q.
Bước 4. Xuất các nghiệm trong S."""

TT_LAP_TIEN = """\
THUẬT TOÁN: PHƯƠNG PHÁP LẶP GIẢI BÀI TOÁN NỘI SUY NGƯỢC (NEWTON TIẾN)

Ý tưởng: thay f(x) bằng đa thức Newton tiến xuất phát từ xₖ, rút t từ số hạng bậc nhất
         để được phương trình t = φ(t), rồi lặp.

Input : N + 1 điểm (xᵢ, yᵢ) cách đều, xᵢ = x₀ + i·h;  giá trị ȳ;  bậc n;
        sai số ε;  số bước tối đa J.
Output: các nghiệm gần đúng x* của phương trình f(x) = ȳ.

Bước 1. Tìm danh sách L các khoảng cách ly và S các nghiệm trùng mốc.
Bước 2. Với mỗi khoảng (xₖ, xₖ₊₁) trong L:
   2.1. Lập bảng sai phân từ các mốc xₖ, xₖ₊₁, ..., xₖ₊ₙ, lấy Δyₖ, Δ²yₖ, ..., Δⁿyₖ.
   2.2. Lập hàm lặp:
          φ(t) = (ȳ - yₖ)/Δyₖ - (1/Δyₖ)·[ (Δ²yₖ/2!)·t(t - 1) + (Δ³yₖ/3!)·t(t - 1)(t - 2)
                 + ... + (Δⁿyₖ/n!)·t(t - 1)...(t - n + 1) ]
   2.3. j := 0;   t₀ := (ȳ - yₖ)/Δyₖ
   2.4. Lặp:  tⱼ₊₁ := φ(tⱼ);   j := j + 1
        đến khi h·|tⱼ - tⱼ₋₁| < ε, hoặc j = J (kết luận không hội tụ).
   2.5. Xuất nghiệm x* := xₖ + tⱼ·h.
Bước 3. Xuất các nghiệm trong S.

Điều kiện hội tụ: |φ'(t)| ≤ q < 1 trên khoảng đang xét."""

TT_LAP_LUI = """\
THUẬT TOÁN: PHƯƠNG PHÁP LẶP GIẢI BÀI TOÁN NỘI SUY NGƯỢC (NEWTON LÙI)

Ý tưởng: thay f(x) bằng đa thức Newton lùi xuất phát từ xₖ₊₁, rút t từ số hạng bậc nhất
         để được phương trình t = ψ(t), rồi lặp.

Input : N + 1 điểm (xᵢ, yᵢ) cách đều, xᵢ = x₀ + i·h;  giá trị ȳ;  bậc n;
        sai số ε;  số bước tối đa J.
Output: các nghiệm gần đúng x* của phương trình f(x) = ȳ.

Bước 1. Tìm danh sách L các khoảng cách ly và S các nghiệm trùng mốc.
Bước 2. Với mỗi khoảng (xₖ, xₖ₊₁) trong L:
   2.1. Lập bảng sai phân từ các mốc xₖ₊₁₋ₙ, ..., xₖ, xₖ₊₁, lấy ∇yₖ₊₁, ..., ∇ⁿyₖ₊₁.
   2.2. Lập hàm lặp:
          ψ(t) = (ȳ - yₖ₊₁)/∇yₖ₊₁ - (1/∇yₖ₊₁)·[ (∇²yₖ₊₁/2!)·t(t + 1)
                 + (∇³yₖ₊₁/3!)·t(t + 1)(t + 2) + ... + (∇ⁿyₖ₊₁/n!)·t(t + 1)...(t + n - 1) ]
   2.3. j := 0;   t₀ := (ȳ - yₖ₊₁)/∇yₖ₊₁
   2.4. Lặp:  tⱼ₊₁ := ψ(tⱼ);   j := j + 1
        đến khi h·|tⱼ - tⱼ₋₁| < ε, hoặc j = J (kết luận không hội tụ).
   2.5. Xuất nghiệm x* := xₖ₊₁ + tⱼ·h   (t nằm trong [-1, 0]).
Bước 3. Xuất các nghiệm trong S.

Điều kiện hội tụ: |ψ'(t)| ≤ q < 1 trên khoảng đang xét."""


def in_thuat_toan(o, ds):
    for i, t in enumerate(ds):
        if i:
            o()
            o("─" * 78)
        o()
        o("\n".join("  " + d if d else "" for d in t.split("\n")))


# ======================================================================
# PHẦN 5. TRÌNH BÀY LỜI GIẢI
# ======================================================================
def mu10(v, so_le=2):
    """Viết số dương nhỏ dạng a·10^b."""
    v = float(v)
    if v < 1e-15:
        return "0" if v == 0 else "< 10⁻¹⁵"
    if v >= 0.1:
        return f"{v:.{so_le + 1}g}"
    a, e = f"{v:.{so_le}e}".split("e")
    return ("" if a == "1" else a + "·") + "10" + mu(int(e))


TEN_DAU = {1: "tăng", -1: "giảm", 0: "không đổi"}


def ky_hieu(o, pp, huong):
    """huong: tập con của {'tien', 'lui'} thực sự được dùng (với phương pháp lặp)."""
    o.muc("I. KÍ HIỆU VÀ CÔNG THỨC")
    o()
    o("  xᵢ, yᵢ       : mốc nội suy và giá trị hàm tại mốc, yᵢ = f(xᵢ)")
    o("  ȳ            : giá trị cho trước;  x* : nghiệm cần tìm (slide kí hiệu x ngang), f(x*) = ȳ")
    o("  (xₖ, xₖ₊₁)   : khoảng cách ly, tức khoảng chứa đúng một nghiệm")
    if pp == "hn":
        o("  Q(y)         : đa thức nội suy của hàm ngược x = f⁻¹(y)")
        o("  aⱼ           : tỷ sai phân cấp j của x theo y, a₀ = x₀, a₁ = (x₁ - x₀)/(y₁ - y₀), ...")
        o()
        o("  Phương pháp hàm ngược: trên khoảng f đơn điệu thì có hàm ngược x = f⁻¹(y).")
        o("  Đổi vai trò: coi yᵢ là mốc, xᵢ là giá trị. Các mốc yᵢ không cách đều nên dùng")
        o("  Newton tiến với tỷ sai phân:")
        o("      Q(y) = a₀ + a₁(y - y₀) + a₂(y - y₀)(y - y₁) + ... + aₙ(y - y₀)...(y - yₙ₋₁)")
        o("  Nghiệm gần đúng:  x* ≈ Q(ȳ).")
        return
    o("  h            : khoảng cách giữa hai mốc liên tiếp")
    o("  tⱼ           : giá trị t ở bước lặp thứ j;   ε : sai số dừng")
    if "tien" in huong:
        o()
        o("  Lặp theo Newton TIẾN từ xₖ, đặt x = xₖ + th, 0 < t < 1:")
        o("      ȳ = yₖ + Δyₖ·t + (Δ²yₖ/2!)·t(t - 1) + (Δ³yₖ/3!)·t(t - 1)(t - 2) + ...")
        o("  Rút t từ số hạng bậc nhất:")
        o("      t = (ȳ - yₖ)/Δyₖ - (1/Δyₖ)·[(Δ²yₖ/2!)·t(t - 1) + ...] = φ(t)")
        o("      t₀ = (ȳ - yₖ)/Δyₖ,   tⱼ₊₁ = φ(tⱼ),   x* ≈ xₖ + tⱼ₊₁·h")
    if "lui" in huong:
        o()
        o("  Lặp theo Newton LÙI từ xₖ₊₁, đặt x = xₖ₊₁ + th, -1 < t < 0:")
        o("      ȳ = yₖ₊₁ + ∇yₖ₊₁·t + (∇²yₖ₊₁/2!)·t(t + 1) + (∇³yₖ₊₁/3!)·t(t + 1)(t + 2) + ...")
        o("  Rút t từ số hạng bậc nhất:")
        o("      t = (ȳ - yₖ₊₁)/∇yₖ₊₁ - (1/∇yₖ₊₁)·[(∇²yₖ₊₁/2!)·t(t + 1) + ...] = ψ(t)")
        o("      t₀ = (ȳ - yₖ₊₁)/∇yₖ₊₁,   tⱼ₊₁ = ψ(tⱼ),   x* ≈ xₖ₊₁ + tⱼ₊₁·h")


def in_cach_ly(o, X, Y, yb, buoc=1):
    o.y(f"Bước {buoc}. Xác định các khoảng cách ly nghiệm của f(x) = {chinh_xac(yb)}")
    ly, dung = khoang_cach_ly(Y, yb)
    o(f"  Xét dấu của zᵢ = yᵢ - ȳ = yᵢ - {ngoac(yb)}. Ở đâu zᵢ·zᵢ₊₁ < 0 thì (xᵢ, xᵢ₊₁) là khoảng cách ly.")
    o()

    def hang(i):
        z = Y[i] - yb
        return [i, chinh_xac(X[i]), chinh_xac(Y[i]), chinh_xac(z), "0" if z == 0 else "+" if z > 0 else "-"]
    if len(X) <= 20:
        o(bang(["i", "xᵢ", "yᵢ", "zᵢ", "dấu"], [hang(i) for i in range(len(X))]))
    elif ly or dung:
        hien = sorted({j for k in ly for j in (k, k + 1)} | set(dung))
        ds, truoc = [], -1
        for i in hien:
            if i != truoc + 1:
                ds.append(["..."] * 5)
            ds.append(hang(i))
            truoc = i
        if truoc != len(X) - 1:
            ds.append(["..."] * 5)
        o(f"  (Bảng có {len(X)} điểm, chỉ ghi các mốc tại chỗ đổi dấu.)")
        o(bang(["i", "xᵢ", "yᵢ", "zᵢ", "dấu"], ds))
    o()
    for i in dung:
        o(f"  • y{cs(i)} = ȳ nên x = {chinh_xac(X[i])} là nghiệm (trùng với mốc).")
    if ly:
        o(f"  Có {len(ly)} khoảng cách ly:")
        for k in ly:
            o(f"  • ({chinh_xac(X[k])}; {chinh_xac(X[k + 1])}),  k = {k}:  "
              f"y{cs(k)} = {chinh_xac(Y[k])},  y{cs(k + 1)} = {chinh_xac(Y[k + 1])}")
    if not ly and not dung:
        o(f"  Các giá trị y trong bảng nằm trong [{chinh_xac(min(Y))}; {chinh_xac(max(Y))}], "
          "zᵢ không đổi dấu")
        o("  nên không tìm thấy nghiệm từ bảng dữ liệu.")
    sot = nghi_sot_nghiem(X, Y, yb)
    for i in sot:
        o(f"  Lưu ý: ȳ rất sát cực trị gần x = {chinh_xac(X[i])}; giữa hai mốc ở đó có thể còn 2 nghiệm")
        o("         mà việc xét dấu tại các mốc không phát hiện được.")
    return ly, dung


def in_don_dieu(o, X, Y, buoc):
    o.y(f"Bước {buoc}. Xác định các khoảng đơn điệu")
    o("  Xét dấu của Δyᵢ = yᵢ₊₁ - yᵢ, gộp các mốc liên tiếp có cùng dấu:")
    o()
    dd = khoang_don_dieu(Y)
    o(bang(["STT", "khoảng", "chỉ số mốc", "số mốc", "tính chất"],
           [[r + 1, f"[{chinh_xac(X[a])}; {chinh_xac(X[b])}]", f"{a} → {b}", b - a + 1, TEN_DAU[s]]
            for r, (a, b, s) in enumerate(dd)]))
    return dd


def in_kiem_tra(o, X, Y, xs, yb):
    v = noi_suy_thuan(X, Y, xs)
    o(f"  Kiểm tra: nội suy thuận bằng {min(8, len(X))} mốc gần x* nhất được f(x*) ≈ {so(v)}, "
      f"lệch ȳ khoảng {mu10(abs(v - yb), 1)}.")


def giai_ham_nguoc(o, X, Y, yb, sm, k, dd, buoc, stt):
    a, b, dau = next(d for d in dd if d[0] <= k and k + 1 <= d[1])
    a2, b2 = bo_cuc_tri(k, a, b, len(X) - 1)
    ds = chon_moc(Y, k, a2, b2, sm, yb)
    x, y = [X[i] for i in ds], [Y[i] for i in ds]
    n = len(ds) - 1
    o.y(f"Bước {buoc}. Nghiệm thứ {stt}: khoảng cách ly ({chinh_xac(X[k])}; {chinh_xac(X[k + 1])})")
    o(f"  Khoảng này nằm trong khoảng đơn điệu [{chinh_xac(X[a])}; {chinh_xac(X[b])}] "
      f"(hàm {TEN_DAU[dau]}), nên có hàm ngược.")
    if len(ds) < sm:
        o(f"  Khoảng đơn điệu chỉ có {b - a + 1} mốc"
          + (", bỏ mốc cực trị thì" if (a2, b2) != (a, b) else " nên") + f" dùng {len(ds)} mốc.")
    if ds != chon_moc(Y, k, a, b, sm, yb):
        bo = [chinh_xac(X[i]) for i, j in ((a, a2), (b, b2)) if i != j]
        o(f"  Không lấy mốc cực trị x = {' và x = '.join(bo)}, vì gần đó f' ≈ 0, hàm ngược có đạo hàm "
          "rất lớn.")
    o(f"  Chọn {len(ds)} mốc bao quanh khoảng cách ly: x từ {chinh_xac(x[0])} đến {chinh_xac(x[-1])} "
      f"(i = {ds[0]}, ..., {ds[-1]}).")
    v, u, T, he, dong, kq = ham_nguoc(x, y, yb)
    if (k == a and a > 0) or (k + 1 == b and b < len(X) - 1):
        o("  Lưu ý: khoảng này sát điểm cực trị, hàm ngược biến thiên rất nhanh ở đó nên kết quả")
        o("         có thể kém chính xác. Nên đối chiếu với phương pháp lặp.")
    o(f"  Đổi vai trò x và y, sắp theo y tăng dần, đánh số lại từ 0; n = {n}.")
    o()
    o("  Bảng tỷ sai phân của x theo y:")
    if n >= 1:
        o(f"  Ví dụ: a₁ = (x₁ - x₀)/(y₁ - y₀) = ({chinh_xac(u[1])} - {ngoac(u[0])})/"
          f"({chinh_xac(v[1])} - {ngoac(v[0])}) = {so(T[1][1])}")
    o()

    def o_bang(i, j):
        if j > i:
            return ""
        t = chinh_xac(T[i][0]) if j == 0 else so(T[i][j])
        return f"[{t}]" if i == j else t
    o(bang(["j", "yⱼ", "xⱼ"] + [f"cấp {j}" for j in range(1, n + 1)],
           [[i, chinh_xac(v[i])] + [o_bang(i, j) for j in range(n + 1)] for i in range(n + 1)],
           cot_dau=2))
    o("  Các số trong ngoặc vuông [ ] (đường chéo chính) là a₀, a₁, ..., aₙ.")
    o()
    o(f"  Q{cs(n)}(y) =")
    o("        " + dang_newton(he, v[:-1], "y"))
    o()
    o(f"  Thay y = ȳ = {chinh_xac(yb)}, với Wⱼ = (ȳ - y₀)(ȳ - y₁)...(ȳ - yⱼ₋₁), W₀ = 1:")
    o()
    o(bang(["j", "aⱼ", "ȳ - yⱼ₋₁", "Wⱼ", "aⱼ·Wⱼ"],
           [[j, so(aj), "" if j == 0 else chinh_xac(yb - v[j - 1]), so(w), so(t)]
            for j, aj, w, t in dong]))
    o()
    o(f"  x* ≈ Q{cs(n)}(ȳ) = tổng cột cuối = {so(kq)}")
    if n >= 2:
        o(f"  Số hạng cuối cùng cỡ {mu10(abs(dong[-1][3]), 1)}, cho thấy độ lớn của sai số.")
    if not X[k] <= kq <= X[k + 1]:
        o("  Lưu ý: kết quả KHÔNG nằm trong khoảng cách ly nên không dùng được. Hãy giảm số mốc,")
        o("         hoặc dùng phương pháp lặp.")
    in_kiem_tra(o, X, Y, kq, yb)
    return kq


def phuong_an_lap(X, Y, yb, k, sm, lui):
    """Chọn mốc và lập hàm lặp cho một hướng."""
    if lui:
        ds = list(range(max(0, k + 2 - sm), k + 2))
    else:
        ds = list(range(k, min(len(X), k + sm)))
    y = [Y[i] for i in ds]
    D, sp, c, ng, p = lap_phi(y, yb, lui)
    q = he_so_co(p, -1 if lui else 0, 0 if lui else 1)
    return dict(ds=ds, D=D, sp=sp, c=c, ng=ng, p=p, q=q, lui=lui)


def chon_huong(X, Y, yb, k, sm, huong):
    """huong: 'tien', 'lui' hoặc 'auto'. Trả về (phương án, lý do)."""
    if huong != "auto":
        return phuong_an_lap(X, Y, yb, k, sm, huong == "lui"), ""
    t, l = (phuong_an_lap(X, Y, yb, k, sm, v) for v in (False, True))
    nt, nl = len(t["ds"]), len(l["ds"])
    if t["q"] < 1 <= l["q"]:
        return t, "Newton lùi có q ≥ 1 nên dùng Newton tiến."
    if l["q"] < 1 <= t["q"]:
        return l, "Newton tiến có q ≥ 1 nên dùng Newton lùi."
    if nl > nt:
        return l, f"Bên phải xₖ chỉ còn {nt} mốc (gần cuối bảng) nên dùng Newton lùi."
    if nt > nl:
        return t, f"Bên trái xₖ₊₁ chỉ còn {nl} mốc (gần đầu bảng) nên dùng Newton tiến."
    return t, "Bên phải xₖ còn đủ mốc nên dùng Newton tiến."


def dang_phi(c, ng):
    """Viết phi(t) = c0 + c2.t(t-1) + ... (bỏ số hạng bậc nhất vì đã rút t)."""
    dong = [("-" if c[0] < 0 else "") + so(abs(c[0]))]
    for j in range(2, len(c)):
        t = so(abs(c[j]))
        if "·" in t:
            t = f"({t})"
        dong.append(("- " if c[j] < 0 else "+ ") + t + "·" + nhan_tu(ng[:j], "t"))
    return ("\n" + " " * 8).join(dong)


def giai_lap(o, X, Y, yb, sm, k, h, huong, eps, buoc, stt):
    pa, ly_do = chon_huong(X, Y, yb, k, sm, huong)
    lui, ds, D, sp, c, ng, p = (pa[v] for v in ("lui", "ds", "D", "sp", "c", "ng", "p"))
    n = len(ds) - 1
    g = k + 1 if lui else k
    ten, dau, goc = ("ψ", "∇", "xₖ₊₁") if lui else ("φ", "Δ", "xₖ")
    yg = "yₖ₊₁" if lui else "yₖ"
    o.y(f"Bước {buoc}. Nghiệm thứ {stt}: khoảng cách ly ({chinh_xac(X[k])}; {chinh_xac(X[k + 1])}), k = {k}")
    if ly_do:
        o("  " + ly_do)
    if len(ds) < sm:
        o(f"  Phía {'trái' if lui else 'phải'} chỉ có {len(ds)} mốc nên dùng {len(ds)} mốc.")
    o(f"  Newton {'lùi' if lui else 'tiến'} xuất phát từ {goc} = {chinh_xac(X[g])}, dùng {len(ds)} mốc "
      f"từ {chinh_xac(X[ds[0]])} đến {chinh_xac(X[ds[-1]])} (bậc n = {n}), h = {so(h)}.")
    o()
    o("  Bảng sai phân (mỗi ô = ô bên trái - ô bên trái, hàng trên):")

    def o_bang(i, j):
        if j > i:
            return ""
        t = chinh_xac(D[i][0]) if j == 0 else so(D[i][j])
        return f"[{t}]" if (i == n if lui else i == j) else t
    o(bang(["i", "xᵢ", "yᵢ"] + [f"cấp {j}" for j in range(1, n + 1)],
           [[ds[i], chinh_xac(X[ds[i]])] + [o_bang(i, j) for j in range(n + 1)] for i in range(n + 1)],
           cot_dau=2))
    o(f"  Các số trong ngoặc vuông [ ] là {yg}, {dau}{yg}, {dau}²{yg}, ..., {dau}{mu(n)}{yg}.")
    o()
    o(f"  Lập hàm lặp, hệ số của các tích là -{dau}ʲ{yg}/(j!·{dau}{yg}):")
    if n >= 2:
        o(f"    ví dụ j = 2:  -({so(sp[2])})/(2!·({so(sp[1])})) = {so(c[2])}")
    o()
    o(f"  {ten}(t) =")
    o("        " + dang_phi(c, ng))
    o()
    t0 = c[0]
    ts, hoi_tu = lap(p, t0, h, eps)
    d1 = min([Fraction(-1 if lui else 0)] + ts) if hoi_tu else Fraction(-1 if lui else 0)
    d2 = max([Fraction(0 if lui else 1)] + ts) if hoi_tu else Fraction(0 if lui else 1)
    q = he_so_co(p, d1, d2)
    o(f"  Kiểm tra hội tụ: q = max|{ten}'(t)| trên [{so(d1)}; {so(d2)}] ≈ {q:.4f} "
      + ("< 1 nên phép lặp hội tụ." if q < 1 else "≥ 1, chưa bảo đảm hội tụ."))
    o()
    o(f"  Lặp với t₀ = (ȳ - {yg})/{dau}{yg} = ({chinh_xac(yb)} - {ngoac(sp[0])})/{ngoac(sp[1])} = {so(t0)},")
    o(f"  dừng khi |xⱼ - xⱼ₋₁| < ε = {mu10(eps, 0) if eps < Fraction(1, 1000) else chinh_xac(eps)}:")
    o()
    hien = ts if len(ts) <= 25 else ts[:12]
    sl = max(SO_LE, 9)

    def ct(v):
        return _co_dinh(v, sl)
    hang = []
    for j, t in enumerate(hien):
        hang.append([j, ct(t), ct(X[g] + t * h), "" if j == 0 else mu10(abs(t - ts[j - 1]) * h)])
    if len(hien) < len(ts):
        hang += [["..."] * 4]
        if hoi_tu:
            j = len(ts) - 1
            hang.append([j, ct(ts[j]), ct(X[g] + ts[j] * h), mu10(abs(ts[j] - ts[j - 1]) * h)])
    o(bang(["j", "tⱼ", f"xⱼ = {goc} + tⱼ·h", "|xⱼ - xⱼ₋₁|"], hang))
    o()
    if not hoi_tu:
        o(f"  Sau {len(ts) - 1} bước dãy lặp KHÔNG hội tụ.")
        o(f"  Hãy thử Newton {'tiến' if lui else 'lùi'}, giảm số mốc, hoặc dùng phương pháp hàm ngược.")
        return None
    J = len(ts) - 1
    xs = X[g] + ts[-1] * h
    o(f"  Sau {J} bước:  t ≈ {ct(ts[-1])},  x* ≈ {goc} + t·h = {chinh_xac(X[g])} + "
      f"{ngoac(ts[-1], ct)}·{so(h)} = {so(xs)}")
    if q < 1:
        ss = q / (1 - q) * float(abs(ts[-1] - ts[-2]) * h)
        o(f"  Sai số của phép lặp: |x* - x{cs(J)}| ≤ q/(1 - q)·|x{cs(J)} - x{cs(J - 1)}| ≈ {mu10(ss, 1)} "
          "(chưa kể sai số nội suy).")
    if not X[k] <= xs <= X[k + 1]:
        o("  Lưu ý: kết quả KHÔNG nằm trong khoảng cách ly nên không dùng được. Hãy đổi hướng lặp")
        o("         hoặc đổi số mốc.")
    in_kiem_tra(o, X, Y, xs, yb)
    return xs


def giai(o, ten, X, Y, yb, pp, sm, huong, eps, co_tt):
    h = buoc_cach_deu(X)
    ten_pp = "HÀM NGƯỢC" if pp == "hn" else "LẶP"
    ly, dung = khoang_cach_ly(Y, yb)
    ds_huong = set()
    if pp == "lap":
        for k in ly:
            ds_huong.add("lui" if chon_huong(X, Y, yb, k, sm, huong)[0]["lui"] else "tien")
        ds_huong = ds_huong or {"tien"}
    o("═" * 78)
    o(f"{ten.upper()}: NỘI SUY NGƯỢC BẰNG PHƯƠNG PHÁP {ten_pp}")
    o("═" * 78)
    o()
    o("Cho bảng dữ liệu:")
    o()
    o(bang_du_lieu(X, Y))
    o()
    o(f"Yêu cầu: giải phương trình f(x) = ȳ với ȳ = {chinh_xac(yb)}.")
    ky_hieu(o, pp, ds_huong)
    if co_tt:
        o.muc("II. THUẬT TOÁN")
        in_thuat_toan(o, [TT_LY] + ([TT_DD, TT_HN] if pp == "hn" else
                                    [t for v, t in (("tien", TT_LAP_TIEN), ("lui", TT_LAP_LUI))
                                     if v in ds_huong]))
    o.muc(f"{'III' if co_tt else 'II'}. LỜI GIẢI CHI TIẾT")
    in_cach_ly(o, X, Y, yb)
    buoc = 2
    dd = None
    if pp == "hn" and ly:
        dd = in_don_dieu(o, X, Y, buoc)
        buoc = 3
    kq = [(X[i], "trùng mốc") for i in dung]
    for r, k in enumerate(ly, 1):
        if pp == "hn":
            v = giai_ham_nguoc(o, X, Y, yb, sm, k, dd, buoc, r)
        else:
            v = giai_lap(o, X, Y, yb, sm, k, h, huong, eps, buoc, r)
        khoang = f"trong ({chinh_xac(X[k])}; {chinh_xac(X[k + 1])})"
        if v is None:
            kq.append((X[k], khoang + ": phép lặp không hội tụ", None))
        elif not X[k] <= v <= X[k + 1]:
            kq.append((X[k], khoang + ": kết quả không hợp lệ, xem lưu ý ở trên", None))
        else:
            kq.append((v, khoang))
        buoc += 1
    o.muc("KẾT LUẬN")
    o()
    if not kq:
        o(f"  Không tìm thấy nghiệm của f(x) = {chinh_xac(yb)} từ bảng dữ liệu.")
    else:
        o(f"  Phương trình f(x) = {chinh_xac(yb)} có {len(kq)} nghiệm tìm được từ bảng dữ liệu:")
        o()
        for i, v in enumerate(sorted(kq, key=lambda t: t[0]), 1):
            if len(v) == 3:
                o(f"    x*{cs(i)}: {v[1]}")
            elif v[1] == "trùng mốc":
                o(f"    x*{cs(i)} = {chinh_xac(v[0])}   ({v[1]})")
            else:
                o(f"    x*{cs(i)} ≈ {so(v[0])}   ({v[1]})")
    o()
    o("  (Máy tính giữ đủ chữ số khi tính, chỉ làm tròn khi viết ra.)")
    return kq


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


def tim_file():
    """Tìm file dữ liệu ở thư mục chứa noi_suy_nguoc.py, thư mục đang chạy và Downloads."""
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
        print("\n   Không thấy file .xlsx hay .csv nào cạnh noi_suy_nguoc.py hoặc trong Downloads.")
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


def nhap_yb(Y):
    def doi(s):
        r = tach_so(s)
        if len(r) != 1:
            raise ValueError("chỉ nhập 1 giá trị")
        return r[0]
    return hoi("\n   Giá trị ȳ (vế phải của f(x) = ȳ): ", None, doi)


def bai_giai():
    ten = hoi("\n   Tên bài (vd: Câu 19a; Enter = Bài làm): ", "Bài làm")
    X, Y = nhap_du_lieu()
    yb = nhap_yb(Y)
    ly, dung = khoang_cach_ly(Y, yb)
    print(f"\n   Tìm thấy {len(ly)} khoảng cách ly"
          + (": " + ", ".join(f"({chinh_xac(X[k])}; {chinh_xac(X[k + 1])})" for k in ly) if ly else "")
          + (f"; nghiệm trùng mốc: {', '.join(chinh_xac(X[i]) for i in dung)}" if dung else ""))
    if not ly and not dung:
        print(f"   (y trong bảng chỉ từ {chinh_xac(min(Y))} đến {chinh_xac(max(Y))}; kiểm tra lại ȳ nếu cần)")
    print("\n   Phương pháp:  1. Hàm ngược    2. Lặp (mốc x phải cách đều)")
    pp = "hn" if chon("   Chọn (Enter = 1): ", ["1", "2"], "1") == "1" else "lap"
    if pp == "lap" and buoc_cach_deu(X) is None:
        print("   >> Các mốc x KHÔNG cách đều nên không dùng được phương pháp lặp.")
        if not co_khong("      Chuyển sang phương pháp hàm ngược?"):
            return
        pp = "hn"
    sm, huong, eps = 2, "auto", Fraction(1, 10 ** 7)
    if ly:
        def doi_sm(s):
            v = int(s)
            if not 2 <= v <= len(X):
                raise ValueError(f"từ 2 đến {len(X)}")
            if v > 10:
                raise ValueError("quá nhiều mốc làm kết quả kém chính xác, nhập từ 2 đến 10")
            return v
        md = min(6, len(X))
        sm = hoi(f"   Dùng bao nhiêu mốc cho mỗi nghiệm? (Enter = {md}): ", md, doi_sm)
    if pp == "lap" and ly:
        print("\n   Hàm lặp lấy từ:  1. Newton tiến (từ xₖ)    2. Newton lùi (từ xₖ₊₁)    3. Tự chọn")
        huong = {"1": "tien", "2": "lui", "3": "auto"}[
            chon("   Chọn (Enter = 3): ", ["1", "2", "3"], "3")]

        def doi_eps(s):
            v = Fraction(s.replace(",", "."))
            if not 0 < v <= Fraction(1, 10):
                raise ValueError("ε là số dương nhỏ, ví dụ 1e-7")
            return max(v, Fraction(1, 10 ** 14))
        eps = hoi("   Sai số dừng ε (vd: 1e-6; Enter = 1e-7): ", eps, doi_eps)
    nhap_so_le(Y)
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    giai(o, ten, X, Y, yb, pp, sm, huong, eps, tt)
    print("\n>>> Đã lưu lời giải vào:", o.luu(ten))


def bai_khoang():
    ten = hoi("\n   Tên bài (Enter = Bài làm): ", "Bài làm")
    X, Y = nhap_du_lieu()
    yb = hoi("\n   Giá trị ȳ (Enter = chỉ tìm khoảng đơn điệu): ", "khong", lambda s: tach_so(s)[0])
    nhap_so_le(Y)
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    o("═" * 78)
    o(f"{ten.upper()}: KHOẢNG ĐƠN ĐIỆU" + ("" if yb == "khong" else " VÀ KHOẢNG CÁCH LY"))
    o("═" * 78)
    o()
    o("Cho bảng dữ liệu:")
    o()
    o(bang_du_lieu(X, Y))
    if tt:
        o.muc("THUẬT TOÁN")
        in_thuat_toan(o, [TT_DD] if yb == "khong" else [TT_DD, TT_LY])
    o.muc("LỜI GIẢI")
    in_don_dieu(o, X, Y, 1)
    if yb != "khong":
        in_cach_ly(o, X, Y, yb, 2)
    print("\n>>> Đã lưu lời giải vào:", o.luu(ten))


def bai_thuat_toan():
    ds = [("Xác định các khoảng cách ly của f(x) = ȳ", [TT_LY]),
          ("Xác định các khoảng đơn điệu", [TT_DD]),
          ("Phương pháp hàm ngược", [TT_HN]),
          ("Phương pháp lặp (Newton tiến và Newton lùi)", [TT_LAP_TIEN, TT_LAP_LUI])]
    print()
    for i, (t, _) in enumerate(ds, 1):
        print(f"     {i}. {t}")

    def doi(s):
        r = [int(v) for v in s.replace(",", " ").split()]
        if any(not 1 <= v <= len(ds) for v in r):
            raise ValueError(f"từ 1 đến {len(ds)}")
        return r
    r = hoi("   Chọn (vd: 1 2; Enter = tất cả): ", range(1, len(ds) + 1), doi)
    ten = hoi("   Tên bài (vd: Câu 18; Enter = Thuật toán): ", "Thuật toán")
    o = BaiLam()
    print("\n")
    o("═" * 78)
    o(ten.upper() + ": THUẬT TOÁN NỘI SUY NGƯỢC")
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
            print("  NỘI SUY NGƯỢC: GIẢI PHƯƠNG TRÌNH f(x) = ȳ")
            print("=" * 60)
            print("  1. Giải f(x) = ȳ (phương pháp hàm ngược hoặc lặp)")
            print("  2. Chỉ tìm khoảng đơn điệu, khoảng cách ly")
            print("  3. Viết thuật toán (câu lý thuyết)")
            print("  0. Thoát")
            c = chon("  Chọn (Enter = 1): ", ["0", "1", "2", "3"], "1")
            if c == "0":
                break
            {"1": bai_giai, "2": bai_khoang, "3": bai_thuat_toan}[c]()
    except (Thoat, KeyboardInterrupt):
        print("\nĐã thoát.")


if __name__ == "__main__":
    main()
