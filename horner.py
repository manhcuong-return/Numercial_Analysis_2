# -*- coding: utf-8 -*-
"""
MỐC NỘI SUY TỐI ƯU, SƠ ĐỒ HORNER, ĐA THỨC TÍCH - nhập dữ liệu, in ra lời giải
============================================================================
Cách chạy:   python horner.py
Không cần cài thêm thư viện, không cần file nào khác.
"""
import math
import os
import re
import sys
from fractions import Fraction

# ======================================================================
# PHẦN 1. ĐỌC ĐA THỨC
# ======================================================================


def cong(p, q, dau=1):
    n = max(len(p), len(q))
    p, q = [Fraction(0)] * (n - len(p)) + p, [Fraction(0)] * (n - len(q)) + q
    return [a + dau * b for a, b in zip(p, q)]


def nhan(p, q):
    r = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def gon(p):
    while len(p) > 1 and p[0] == 0:
        p = p[1:]
    return p


class DocDaThuc:
    """Đọc đa thức viết tay, ví dụ 3x^3 - 2x - 1, (x - 1)(x + 2), x²/2 + 1. Hệ số bậc cao trước."""

    def __init__(self, s):
        s = re.sub("[⁰¹²³⁴⁵⁶⁷⁸⁹]+", lambda m: "^" + m.group().translate(
            str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")), s)
        for a, b in (("**", "^"), ("·", "*"), ("−", "-"), ("–", "-"), ("[", "("), ("]", ")"), ("X", "x")):
            s = s.replace(a, b)
        s = re.sub(r"(?<=\d),(?=\d)", ".", s)
        self.tk = re.findall(r"\d+\.?\d*|\.\d+|\S", s)
        self.i = 0
        for t in self.tk:
            if not re.fullmatch(r"\d+\.?\d*|\.\d+|[-+*/^()x]", t):
                raise ValueError(f"không hiểu '{t}'; viết đa thức theo x, ví dụ 3x^3 - 2x - 1")
        if not self.tk:
            raise ValueError("chưa nhập đa thức")
        self.p = gon(self._tong())
        if self.i < len(self.tk):
            raise ValueError(f"không hiểu chỗ '{self.tk[self.i]}'")

    def _xem(self):
        return self.tk[self.i] if self.i < len(self.tk) else None

    def _tong(self):
        a = self._tich()
        while self._xem() in ("+", "-"):
            d = 1 if self._xem() == "+" else -1
            self.i += 1
            a = cong(a, self._tich(), d)
        return a

    def _tich(self):
        a = self._dau()
        while self._xem() not in (None, "+", "-", ")"):
            t = self._xem()
            if t in "*/":
                self.i += 1
                b = self._dau()
            else:
                b = self._mu()
            if t == "/":
                b = gon(b)
                if len(b) > 1 or b[0] == 0:
                    raise ValueError("chỉ được chia cho một số khác 0")
                a = [c / b[0] for c in a]
            else:
                a = nhan(a, b)
        return a

    def _dau(self):
        if self._xem() in ("-", "+"):
            d = -1 if self._xem() == "-" else 1
            self.i += 1
            return [d * c for c in self._dau()]
        return self._mu()

    def _mu(self):
        t = self._xem()
        if t is None:
            raise ValueError("đa thức chưa viết hết")
        self.i += 1
        if t == "x":
            a = [Fraction(1), Fraction(0)]
        elif t == "(":
            a = self._tong()
            if self._xem() != ")":
                raise ValueError("thiếu dấu )")
            self.i += 1
        elif t[0].isdigit() or t[0] == ".":
            a = [Fraction(t)]
        else:
            raise ValueError(f"không hiểu chỗ '{t}'")
        if self._xem() == "^":
            self.i += 1
            m = self._xem()
            if m is None or not m.isdigit() or int(m) > 60:
                raise ValueError("số mũ phải là số nguyên không âm")
            self.i += 1
            r = [Fraction(1)]
            for _ in range(int(m)):
                r = nhan(r, a)
            a = r
        return a


# ======================================================================
# PHẦN 2. CÁC THUẬT TOÁN (tính bằng phân số chính xác)
# ======================================================================


def horner(a, c):
    """b_0 = a_0, b_i = b_(i-1)*c + a_i. Phần tử cuối là P(c), phần còn lại là hệ số của thương."""
    b = [a[0]]
    for v in a[1:]:
        b.append(b[-1] * c + v)
    return b


def horner_lap(a, c):
    """Các hàng của sơ đồ Horner lặp; phần tử cuối của hàng k là P^(k)(c)/k!."""
    hang, p = [], list(a)
    while p:
        b = horner(p, c)
        hang.append(b)
        p = b[:-1]
    return hang


def nhan_x_tru_c(a, c):
    """Hệ số của P(x)*(x - c)."""
    return [a[0]] + [a[i] - c * a[i - 1] for i in range(1, len(a))] + [-c * a[-1]]


def da_thuc_tich(xk):
    """Các hàng hệ số của w_0 = 1, w_1, ..., w_(n+1)."""
    w = [Fraction(1)]
    hang = [w]
    for c in xk:
        w = nhan_x_tru_c(w, c)
        hang.append(w)
    return hang


def dao_ham(p, m=1):
    for _ in range(m):
        n = len(p) - 1
        p = [c * (n - i) for i, c in enumerate(p[:-1])] if n > 0 else [Fraction(0)]
    return p


def moc_toi_uu(n, a, b):
    """n mốc Chebyshev trên [a, b], tăng dần. Trả về [(i, t_i, x_i)]."""
    kq = []
    for i in range(1, n + 1):
        t = 0.0 if 2 * i - 1 == n else -math.cos((2 * i - 1) * math.pi / (2 * n))
        kq.append((i, t, float((a + b) / 2) + float((b - a) / 2) * t))
    return kq


# ======================================================================
# PHẦN 3. ĐỊNH DẠNG SỐ, BẢNG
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
# PHẦN 4. XÂY DỰNG CÔNG THỨC VÀ THUẬT TOÁN (viết vào bài thi)
# ======================================================================
CT_MOC = """\
XÂY DỰNG CÔNG THỨC n MỐC NỘI SUY TỐI ƯU

1) Đặt vấn đề. Nội suy hàm f trên [a, b] với n mốc x₁, x₂, ..., xₙ thì sai số là
        f(x) - Pₙ₋₁(x) = [f⁽ⁿ⁾(ξ)/n!]·ω(x),    ω(x) = (x - x₁)(x - x₂)...(x - xₙ)
   Đại lượng f⁽ⁿ⁾(ξ) phụ thuộc hàm f, chỉ có ω(x) phụ thuộc cách chọn mốc. Các mốc gọi là
   tối ưu nếu làm cho max|ω(x)| trên đoạn đang xét đạt giá trị nhỏ nhất.

2) Trên đoạn [-1, 1]. Xét đa thức Chebyshev:
        Tₙ(x) = cos(n·arccos x),   x ∈ [-1, 1]
   - Đặt x = cos θ. Từ cos((n + 1)θ) + cos((n - 1)θ) = 2cos θ·cos(nθ) suy ra
        T₀(x) = 1,   T₁(x) = x,   Tₙ₊₁(x) = 2x·Tₙ(x) - Tₙ₋₁(x)
     nên Tₙ là đa thức bậc n, hệ số của xⁿ là 2ⁿ⁻¹.
   - |Tₙ(x)| ≤ 1 trên [-1, 1], và Tₙ đạt giá trị ±1 luân phiên dấu tại n + 1 điểm
        zₖ = cos(kπ/n),   Tₙ(zₖ) = (-1)ᵏ,   k = 0, 1, ..., n.
   Đặt Hₙ(x) = Tₙ(x)/2ⁿ⁻¹ thì Hₙ có hệ số bậc cao nhất bằng 1 và max|Hₙ| = 1/2ⁿ⁻¹.

   Khẳng định: mọi đa thức Q bậc n có hệ số bậc cao nhất bằng 1 đều có max|Q| ≥ 1/2ⁿ⁻¹.
   Chứng minh: giả sử max|Q| < 1/2ⁿ⁻¹. Xét D = Hₙ - Q, bậc không quá n - 1. Tại các điểm zₖ,
   |Hₙ(zₖ)| = 1/2ⁿ⁻¹ > |Q(zₖ)| nên D(zₖ) cùng dấu với Hₙ(zₖ), tức là D đổi dấu luân phiên tại
   n + 1 điểm. Do đó D có ít nhất n nghiệm, mà bậc của D không quá n - 1, nên D ≡ 0, vô lý.

   Vậy max|ω| nhỏ nhất khi ω = Hₙ, tức là các mốc tối ưu là n nghiệm của Tₙ:
        cos(nθ) = 0  ⇔  θ = (2i - 1)π/(2n)
        tᵢ = cos[(2i - 1)π/(2n)],   i = 1, 2, ..., n,     max|ω(x)| = 1/2ⁿ⁻¹
   Dãy này giảm dần. Đổi thứ tự i → n + 1 - i, do cos(π - θ) = -cos θ, được dãy TĂNG DẦN:
        tᵢ = -cos[(2i - 1)π/(2n)],   i = 1, 2, ..., n

3) Trên đoạn [a, b] bất kỳ. Phép đổi biến
        x = (a + b)/2 + [(b - a)/2]·t
   đưa t ∈ [-1, 1] thành x ∈ [a, b] và giữ nguyên thứ tự. Khi đó x - xᵢ = [(b - a)/2](t - tᵢ), nên
        ω(x) = [(b - a)/2]ⁿ·(t - t₁)(t - t₂)...(t - tₙ)
   và max|ω| nhỏ nhất khi các tᵢ là mốc tối ưu trên [-1, 1]. Vậy n mốc tối ưu tăng dần trên [a, b] là
        xᵢ = (a + b)/2 - [(b - a)/2]·cos[(2i - 1)π/(2n)],   i = 1, 2, ..., n
        max|ω(x)| = [(b - a)/2]ⁿ/2ⁿ⁻¹ = 2·[(b - a)/4]ⁿ"""

TT_MOC = """\
THUẬT TOÁN: XÁC ĐỊNH n MỐC NỘI SUY TỐI ƯU TĂNG DẦN TRÊN [a, b]

Input : số mốc n ≥ 1;  hai đầu mút a < b.
Output: x₁ < x₂ < ... < xₙ thuộc (a, b).

Bước 1. c := (a + b)/2;   r := (b - a)/2.
Bước 2. Với i = 1, 2, ..., n:
          tᵢ := -cos[(2i - 1)π/(2n)]
          xᵢ := c + r·tᵢ
Bước 3. Xuất x₁, x₂, ..., xₙ.

(Vì (2i - 1)π/(2n) tăng từ 0 đến π nên cos giảm, do đó xᵢ tăng dần, không cần sắp xếp.)"""

TT_GT = """\
THUẬT TOÁN: TÍNH GIÁ TRỊ ĐA THỨC TẠI x = c BẰNG SƠ ĐỒ HORNER

Ý tưởng: viết P(x) = a₀xⁿ + a₁xⁿ⁻¹ + ... + aₙ = (...((a₀x + a₁)x + a₂)x + ... + aₙ₋₁)x + aₙ,
         chỉ cần n phép nhân và n phép cộng.

Input : bậc n;  các hệ số a₀, a₁, ..., aₙ (bậc cao trước, bậc thiếu ghi 0);  số c.
Output: P(c).

Bước 1. b₀ := a₀.
Bước 2. Với i = 1, 2, ..., n:    bᵢ := bᵢ₋₁·c + aᵢ.
Bước 3. Xuất P(c) := bₙ."""

TT_CHIA = """\
THUẬT TOÁN: CHIA ĐA THỨC P(x) CHO x - c BẰNG SƠ ĐỒ HORNER

Ý tưởng: tìm Q(x) = b₀xⁿ⁻¹ + b₁xⁿ⁻² + ... + bₙ₋₁ và số r sao cho P(x) = (x - c)Q(x) + r.
         Đồng nhất hệ số hai vế:
            xⁿ   : a₀ = b₀
            xⁿ⁻ⁱ : aᵢ = bᵢ - c·bᵢ₋₁   ⇒   bᵢ = bᵢ₋₁·c + aᵢ,   i = 1, ..., n - 1
            x⁰   : aₙ = r - c·bₙ₋₁    ⇒   r = bₙ₋₁·c + aₙ
         Đây chính là các số trong sơ đồ Horner. Thay x = c được r = P(c).

Input : n ≥ 1;  các hệ số a₀, a₁, ..., aₙ;  số c.
Output: thương Q(x) (hệ số b₀, ..., bₙ₋₁) và phần dư r.

Bước 1. b₀ := a₀.
Bước 2. Với i = 1, 2, ..., n:    bᵢ := bᵢ₋₁·c + aᵢ.
Bước 3. Xuất Q(x) = b₀xⁿ⁻¹ + b₁xⁿ⁻² + ... + bₙ₋₁  và  r := bₙ."""

TT_DH = """\
THUẬT TOÁN: TÍNH ĐẠO HÀM CẤP k CỦA P(x) TẠI x = c BẰNG SƠ ĐỒ HORNER

Ý tưởng: chia liên tiếp cho x - c:
            P = (x - c)Q₁ + r₀,   Q₁ = (x - c)Q₂ + r₁,   Q₂ = (x - c)Q₃ + r₂,   ...
         suy ra  P(x) = r₀ + r₁(x - c) + r₂(x - c)² + ... + rₙ(x - c)ⁿ.
         So với khai triển Taylor của P tại c:  rₖ = P⁽ᵏ⁾(c)/k!,  hay  P⁽ᵏ⁾(c) = k!·rₖ.

Input : bậc n;  các hệ số a₀, a₁, ..., aₙ;  số c;  cấp đạo hàm k ≥ 0.
Output: P⁽ᵏ⁾(c).

Bước 1. Nếu k > n thì xuất P⁽ᵏ⁾(c) := 0 và dừng.
Bước 2. Gán bᵢ := aᵢ,  i = 0, 1, ..., n.
Bước 3. Với j = 0, 1, ..., k:                (lần chia thứ j + 1)
          với i = 1, 2, ..., n - j:    bᵢ := bᵢ₋₁·c + bᵢ
        (sau lần lặp j, phần dư là rⱼ = bₙ₋ⱼ, còn b₀, ..., bₙ₋ⱼ₋₁ là hệ số của thương)
Bước 4. Xuất P⁽ᵏ⁾(c) := k!·bₙ₋ₖ."""

TT_NHAN = """\
THUẬT TOÁN: NHÂN ĐA THỨC P(x) VỚI x - c

Ý tưởng: P(x)(x - c) = x·P(x) - c·P(x). Với P(x) = a₀xⁿ + a₁xⁿ⁻¹ + ... + aₙ, đồng nhất hệ số
         của R(x) = P(x)(x - c) = b₀xⁿ⁺¹ + b₁xⁿ + ... + bₙ₊₁:
            b₀ = a₀;    bᵢ = aᵢ - c·aᵢ₋₁, i = 1, ..., n;    bₙ₊₁ = -c·aₙ

Input : bậc n;  các hệ số a₀, a₁, ..., aₙ;  số c.
Output: các hệ số b₀, b₁, ..., bₙ₊₁ của P(x)(x - c).

Bước 1. b₀ := a₀.
Bước 2. Với i = 1, 2, ..., n:    bᵢ := aᵢ - c·aᵢ₋₁.
Bước 3. bₙ₊₁ := -c·aₙ.
Bước 4. Xuất b₀, b₁, ..., bₙ₊₁."""

TT_TICH = """\
THUẬT TOÁN: XÁC ĐỊNH HỆ SỐ CỦA ĐA THỨC TÍCH wₙ₊₁(x) = (x - x₀)(x - x₁)...(x - xₙ)

Ý tưởng: w₀(x) = 1,  wₖ₊₁(x) = wₖ(x)·(x - xₖ), k = 0, 1, ..., n. Mỗi bước là một phép nhân đa thức
         với x - xₖ như ở ý a).

Input : các số x₀, x₁, ..., xₙ.
Output: các hệ số p₀, p₁, ..., pₙ₊₁:   wₙ₊₁(x) = p₀xⁿ⁺¹ + p₁xⁿ + ... + pₙ₊₁.

Bước 1. p₀ := 1.                               (w₀ = 1)
Bước 2. Với k = 0, 1, ..., n:                  (p₀, ..., pₖ đang là hệ số của wₖ)
          pₖ₊₁ := -xₖ·pₖ
          với i = k, k - 1, ..., 1:    pᵢ := pᵢ - xₖ·pᵢ₋₁
          (p₀ = 1 giữ nguyên; tính i giảm dần để không ghi đè giá trị cũ)
Bước 3. Xuất p₀, p₁, ..., pₙ₊₁."""

LY_THUYET = [("Câu 3a: xây dựng công thức n mốc nội suy tối ưu", CT_MOC),
             ("Câu 3b: thuật toán xác định n mốc tối ưu", TT_MOC),
             ("Câu 4a: tính giá trị đa thức (Horner)", TT_GT),
             ("Câu 4b: chia đa thức cho x - c (Horner)", TT_CHIA),
             ("Câu 4c: đạo hàm cấp k tại c (Horner)", TT_DH),
             ("Câu 5a: nhân đa thức với x - c", TT_NHAN),
             ("Câu 5b: hệ số của đa thức tích", TT_TICH)]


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


def lt(j, b="x"):
    return "1" if j == 0 else b if j == 1 else b + mu(j)


def x_tru(c):
    return "x" if c == 0 else f"(x {'-' if c > 0 else '+'} {chinh_xac(abs(c))})"


def tieu_de(o, ten, s):
    o("═" * 78)
    o(f"{ten.upper()}: {s}")
    o("═" * 78)


def giai_moc(o, ten, n, a, b, co_ct, co_tt):
    tieu_de(o, ten, "XÁC ĐỊNH n MỐC NỘI SUY TỐI ƯU")
    o()
    o(f"Yêu cầu: tìm n = {n} mốc nội suy tối ưu, tăng dần trên đoạn [{chinh_xac(a)}; {chinh_xac(b)}].")
    o.muc("I. KÍ HIỆU")
    o()
    o("  n : số mốc;   xᵢ : mốc nội suy trên [a, b];   tᵢ : mốc tương ứng trên [-1, 1], i = 1, ..., n")
    o("  ω(x) = (x - x₁)(x - x₂)...(x - xₙ) : đa thức trong công thức sai số nội suy")
    m = 2
    if co_ct:
        o.muc("II. XÂY DỰNG CÔNG THỨC")
        in_van_ban(o, [CT_MOC])
        m += 1
    if co_tt:
        o.muc(f"{'II' if m == 2 else 'III'}. THUẬT TOÁN")
        in_van_ban(o, [TT_MOC])
        m += 1
    o.muc({2: "II", 3: "III", 4: "IV"}[m] + ". LỜI GIẢI CHI TIẾT")
    c, r = (a + b) / 2, (b - a) / 2
    o.y("Bước 1. Tâm và nửa độ dài của đoạn")
    o(f"  (a + b)/2 = {so(c)},   (b - a)/2 = {so(r)}")
    o.y("Bước 2. Tính các mốc")
    ct = f"xᵢ = {so(c)} - {so(r)}·cos[(2i - 1)π/{2 * n}]" if c else \
        f"xᵢ = -{'' if r == 1 else so(r) + '·'}cos[(2i - 1)π/{2 * n}]"
    o(f"  {ct},   i = 1, 2, ..., {n}")
    o()
    M = moc_toi_uu(n, a, b)
    hang = []
    for i, t, x in M:
        g = Fraction(2 * i - 1, 2 * n)
        tu = "" if g.numerator == 1 else str(g.numerator)
        hang.append([i, f"{tu}π/{g.denominator}", so(t), so(x)])
    o(bang(["i", "(2i - 1)π/(2n)", "tᵢ = -cos[(2i - 1)π/(2n)]", "xᵢ"], hang))
    o.y("Bước 3. Giá trị nhỏ nhất của max|ω(x)|")
    v = 2 * (r / 2) ** n
    o(f"  max|ω(x)| = 2·[(b - a)/4]ⁿ = 2·({so(r / 2)}){mu(n)} = {chinh_xac(v) if (v * 10 ** 10).denominator == 1 else so(v)}")
    o.muc("KẾT LUẬN")
    o()
    o(f"  {n} mốc nội suy tối ưu trên [{chinh_xac(a)}; {chinh_xac(b)}], tăng dần:")
    ds = [f"x{cs(i)} ≈ {so(x)}" if x != round(x, 6) else f"x{cs(i)} = {so(x)}" for i, _, x in M]
    for i in range(0, n, 4):
        o("    " + ",   ".join(ds[i:i + 4]))
    return M


def giai_horner(o, ten, a, ds_c, co_tt):
    n = len(a) - 1
    tieu_de(o, ten, "SƠ ĐỒ HORNER")
    o()
    o(f"Cho P(x) = {da_thuc(a, moi_dong=12)}")
    o("Yêu cầu: tính giá trị đa thức, thương và phần dư của phép chia P(x) cho x - c, đạo hàm các cấp")
    o("         của P(x) tại c = " + ";  ".join(chinh_xac(c) for c in ds_c) + ".")
    o.muc("I. KÍ HIỆU")
    o()
    o("  P(x) = a₀xⁿ + a₁xⁿ⁻¹ + ... + aₙ : đa thức bậc n, hệ số viết từ bậc cao xuống bậc thấp")
    o("  bᵢ : các số trong sơ đồ Horner;   Q(x), r : thương và phần dư khi chia P(x) cho x - c")
    o("  rₖ : phần dư ở lần chia thứ k + 1;   P⁽ᵏ⁾(c) : đạo hàm cấp k tại c, P⁽ᵏ⁾(c) = k!·rₖ")
    if co_tt:
        o.muc("II. THUẬT TOÁN")
        in_van_ban(o, [TT_GT, TT_CHIA, TT_DH])
    o.muc(("III" if co_tt else "II") + ". LỜI GIẢI CHI TIẾT")
    o()
    o(f"  Bậc n = {n}. Các hệ số: " + ",  ".join(f"a{cs(i)} = {so(v)}" for i, v in enumerate(a)))
    thieu = [n - i for i, v in enumerate(a) if v == 0]
    if thieu:
        o("  (Đa thức không có số hạng " + ", ".join(lt(j) if j else "tự do" for j in thieu) + " nên hệ số tương ứng là 0.)")
    kq = []
    for c in ds_c:
        o()
        o("─" * 78)
        o(f"  TRƯỜNG HỢP c = {chinh_xac(c)}")
        o("─" * 78)
        H = horner_lap(a, c)
        b = H[0]
        o.y(f"a) Giá trị P({chinh_xac(c)})")
        o(f"    b₀ = a₀ = {so(b[0])}")
        for i in range(1, n + 1):
            o(f"    b{cs(i)} = b{cs(i - 1)}·c + a{cs(i)} = {ngoac(b[i - 1], so)}·{ngoac(c)} + {ngoac(a[i], so)} = {so(b[i])}")
        o()
        o("  Viết thành bảng:")
        o()
        o(bang(["c = " + chinh_xac(c)] + [lt(j) for j in range(n, -1, -1)],
               [["aᵢ"] + [so(v) for v in a],
                ["bᵢ₋₁·c", ""] + [so(b[i - 1] * c) for i in range(1, n + 1)],
                ["bᵢ"] + [so(v) for v in b[:-1]] + [f"[{so(b[-1])}]"]]))
        o()
        o(f"  Vậy P({chinh_xac(c)}) = b{cs(n)} = {so(b[-1])}.")
        if n >= 1:
            o.y(f"b) Chia P(x) cho {x_tru(c).strip('()')}")
            q = b[:-1]
            o("  Các số b₀, ..., bₙ₋₁ là hệ số của thương, bₙ là phần dư:")
            o(f"    Q(x) = {da_thuc(q, moi_dong=12)},    r = {so(b[-1])}")
            ve = f"{x_tru(c)}·({da_thuc(q, moi_dong=12)})"
            o(f"    P(x) = {ve}" + ("" if b[-1] == 0 else f" {'+' if b[-1] > 0 else '-'} {so(abs(b[-1]))}"))
            assert gon(cong(nhan(q, [Fraction(1), -c]), [b[-1]])) == gon(list(a))
        o.y(f"c) Đạo hàm các cấp tại c = {chinh_xac(c)}")
        o("  Chia liên tiếp cho x - c, mỗi hàng lấy từ thương của hàng trên. Số trong [ ] là phần dư rₖ:")
        o()
        hang = [["aᵢ"] + [so(v) for v in a]]
        for k, h in enumerate(H):
            hang.append([f"k = {k}"] + [so(v) for v in h[:-1]] + [f"[{so(h[-1])}]"] + [""] * k)
        o(bang([""] + [lt(j) for j in range(n, -1, -1)], hang))
        o()
        hang = []
        for k, h in enumerate(H):
            d = math.factorial(k) * h[-1]
            p = dao_ham(a, k)
            assert horner(p, c)[-1] == d
            hang.append([k, so(h[-1]), math.factorial(k), so(d), da_thuc(p, moi_dong=12)])
        o(bang(["k", "rₖ", "k!", "P⁽ᵏ⁾(c) = k!·rₖ", "kiểm tra: P⁽ᵏ⁾(x)"], hang))
        o(f"  Thay x = {chinh_xac(c)} vào các đạo hàm ở cột cuối cũng được đúng các giá trị trên.")
        o(f"  Các đạo hàm cấp lớn hơn {n} đều bằng 0.")
        kq.append((c, b, H))
    o.muc("KẾT LUẬN")
    for c, b, H in kq:
        o()
        o(f"  Tại c = {chinh_xac(c)}:")
        o(f"    P({chinh_xac(c)}) = {so(b[-1])}")
        if n >= 1:
            o(f"    Thương Q(x) = {da_thuc(b[:-1], moi_dong=12)};   phần dư r = {so(b[-1])}")
        o("    " + ";   ".join(f"{ten_dh(k)}({chinh_xac(c)}) = {so(math.factorial(k) * h[-1])}"
                              for k, h in enumerate(H) if k))
    return kq


def ten_dh(k):
    return "P" + (chr(39) * k if k <= 3 else f"⁽{mu(k)}⁾")


def giai_nhan(o, ten, a, c, co_tt):
    n = len(a) - 1
    b = nhan_x_tru_c(a, c)
    tieu_de(o, ten, "NHÂN ĐA THỨC VỚI x - c")
    o()
    o(f"Cho P(x) = {da_thuc(a, moi_dong=12)} và c = {chinh_xac(c)}.")
    o(f"Yêu cầu: tính R(x) = P(x)·{x_tru(c)}.")
    if co_tt:
        o.muc("I. THUẬT TOÁN")
        in_van_ban(o, [TT_NHAN])
    o.muc(("II" if co_tt else "I") + ". LỜI GIẢI CHI TIẾT")
    o()
    o("  P(x) = a₀xⁿ + ... + aₙ,  R(x) = b₀xⁿ⁺¹ + ... + bₙ₊₁:")
    o()
    o(f"    b₀ = a₀ = {so(b[0])}")
    for i in range(1, n + 1):
        o(f"    b{cs(i)} = a{cs(i)} - c·a{cs(i - 1)} = {so(a[i])} - {ngoac(c)}·{ngoac(a[i - 1], so)} = {so(b[i])}")
    o(f"    b{cs(n + 1)} = -c·a{cs(n)} = -{ngoac(c)}·{ngoac(a[n], so)} = {so(b[-1])}")
    o()
    o(bang([""] + [lt(j) for j in range(n + 1, -1, -1)],
           [["x·P(x)"] + [so(v) for v in a] + ["0"], ["-c·P(x)", "0"] + [so(-c * v) for v in a],
            ["R(x)"] + [so(v) for v in b]]))
    o.muc("KẾT LUẬN")
    o()
    o(f"  R(x) = {da_thuc(b, moi_dong=12)}")
    return b


def giai_tich(o, ten, xk, co_tt):
    n = len(xk) - 1
    tieu_de(o, ten, "DẠNG CHÍNH TẮC CỦA ĐA THỨC TÍCH")
    o()
    o("Cho các giá trị: " + ";  ".join(f"x{cs(i)} = {chinh_xac(v)}" for i, v in enumerate(xk)) + f"   (n = {n}).")
    o(f"Yêu cầu: xác định dạng chính tắc của w{cs(n + 1)}(x) = {nhan_tu(xk)}.")
    if co_tt:
        o.muc("I. THUẬT TOÁN")
        in_van_ban(o, [TT_NHAN, TT_TICH])
    o.muc(("II" if co_tt else "I") + ". LỜI GIẢI CHI TIẾT")
    W = da_thuc_tich(xk)
    o()
    o("  Bắt đầu từ w₀(x) = 1. Mỗi hàng bằng hàng trên nhân với nhân tử ghi ở cột 2, theo công thức")
    o("      (hệ số mới) = (hệ số cùng bậc thấp hơn 1 ở hàng trên) - xₖ·(hệ số cùng cột ở hàng trên).")
    o()
    o(bang(["đa thức", "nhân với"] + [lt(j) for j in range(n + 1, -1, -1)],
           [[f"w{cs(k)}", "" if k == 0 else x_tru(xk[k - 1])] + ["0"] * (n + 1 - k) + [so(v) for v in w]
            for k, w in enumerate(W)], cot_dau=2))
    if n >= 1:
        o()
        w1, w2, c = W[1], W[2], xk[1]
        o(f"  Ví dụ từ w₁ = {da_thuc(w1)} sang w₂ (nhân với {x_tru(c)}):")
        o(f"    hệ số x²: {so(w2[0])}")
        o(f"    hệ số x : {so(w1[1])} - {ngoac(c)}·{so(w1[0])} = {so(w2[1])}")
        o(f"    tự do   : -{ngoac(c)}·{ngoac(w1[1], so)} = {so(w2[2])}")
    o()
    o("  Viết từng đa thức:")
    for k, w in enumerate(W[1:], 1):
        o(f"    w{cs(k)}(x) = {da_thuc(w, moi_dong=12)}")
    p = W[-1]
    for v in xk:
        assert horner(p, v)[-1] == 0
    o()
    S, T = sum(xk), Fraction(1)
    for v in xk:
        T *= v
    o("  Kiểm tra: thay từng xₖ vào kết quả (bằng sơ đồ Horner) đều được 0;")
    o(f"            tổng các xₖ = {so(S)} = -(hệ số của {lt(n)});   tích các xₖ = {so(T)} = "
      f"{'' if (n + 1) % 2 == 0 else '-'}(hệ số tự do).")
    o.muc("KẾT LUẬN")
    o()
    o(f"  w{cs(n + 1)}(x) = {nhan_tu(xk)}")
    o(f"  {' ' * (len(cs(n + 1)) + 4)} = {da_thuc(p, moi_dong=12)}")
    return p


# ======================================================================
# PHẦN 6. NHẬP DỮ LIỆU VÀ MENU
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


def co_khong(cau, mac_dinh="c"):
    return chon(cau + (" (c/k, Enter = có): " if mac_dinh == "c" else " (c/k, Enter = không): "),
                ["c", "k", "C", "K"], mac_dinh).lower() == "c"


def nhap_da_thuc():
    print("\n   Nhập đa thức như trong đề, ví dụ: 3x^3 - 2x - 1")
    print("   (hoặc chỉ gõ các hệ số từ bậc cao xuống, đủ cả số 0, ví dụ: 3 0 -2 -1)")

    def doi(s):
        s = s.split("=")[-1].strip()
        if re.fullmatch(r"[-+\d.,/\s]+", s) and len(s.split()) > 1:
            try:
                p = gon([thanh_so(t.strip(",")) for t in s.split()])
            except (ValueError, ZeroDivisionError):
                raise ValueError("dãy hệ số chưa đúng")
        else:
            p = DocDaThuc(s).p
        if len(p) > 31:
            raise ValueError("bậc quá lớn (tối đa 30)")
        return p
    a = hoi("   P(x) = ", None, doi)
    print(f"        → hiểu là: P(x) = {da_thuc(a, moi_dong=40)}")
    return a


def nhap_le(ds):
    global SO_LE
    le = 0
    for v in ds:
        while le < 12 and (Fraction(v) * 10 ** le).denominator != 1:
            le += 1
    md = max(7, le)

    def doi(s):
        v = int(s)
        if not 3 <= v <= 15:
            raise ValueError("từ 3 đến 15")
        return v
    SO_LE = hoi(f"   Số chữ số sau dấu phẩy khi in (Enter = {md}): ", md, doi)


def luu(o, ten):
    print("\n>>> Đã lưu lời giải vào:", o.luu(ten))


def bai_moc():
    ten = hoi("\n   Tên bài (vd: Câu 3c; Enter = Bài làm): ", "Bài làm")

    def doi_n(s):
        v = int(s)
        if not 1 <= v <= 200:
            raise ValueError("n từ 1 đến 200")
        return v
    n = hoi("   Số mốc n: ", None, doi_n)
    while True:
        a = hoi("   a (Enter = -1): ", Fraction(-1), thanh_so)
        b = hoi("   b (Enter = 1): ", Fraction(1), thanh_so)
        if a < b:
            break
        print("   >> Phải có a < b. Nhập lại.")
    nhap_le([])
    ct = co_khong("   Viết cả phần xây dựng công thức?")
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    giai_moc(o, ten, n, a, b, ct, tt)
    luu(o, ten)


def bai_horner():
    ten = hoi("\n   Tên bài (vd: Câu 4d; Enter = Bài làm): ", "Bài làm")
    a = nhap_da_thuc()
    ds_c = hoi("   Giá trị c (một hoặc nhiều, vd: 0 2.15): ", None, tach_so)
    # số chữ số đủ để ghi chính xác P(c)
    nhap_le([v for c in ds_c for h in horner_lap(a, c) for v in h])
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    giai_horner(o, ten, a, ds_c, tt)
    luu(o, ten)


def bai_nhan():
    ten = hoi("\n   Tên bài (Enter = Bài làm): ", "Bài làm")
    a = nhap_da_thuc()
    c = hoi("   c (nhân với x - c): ", None, thanh_so)
    nhap_le(nhan_x_tru_c(a, c))
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    giai_nhan(o, ten, a, c, tt)
    luu(o, ten)


def bai_tich():
    ten = hoi("\n   Tên bài (vd: Câu 5c; Enter = Bài làm): ", "Bài làm")

    def doi(s):
        r = tach_so(s)
        if len(r) > 25:
            raise ValueError("tối đa 25 giá trị")
        return r
    xk = hoi("   Các giá trị x₀, x₁, ..., xₙ (vd: 2; 2.4; 2.7): ", None, doi)
    nhap_le([v for w in da_thuc_tich(xk) for v in w])
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    giai_tich(o, ten, xk, tt)
    luu(o, ten)


def bai_ly_thuyet():
    print()
    for i, (t, _) in enumerate(LY_THUYET, 1):
        print(f"     {i}. {t}")

    def doi(s):
        r = [int(v) for v in s.replace(",", " ").split()]
        if any(not 1 <= v <= len(LY_THUYET) for v in r):
            raise ValueError(f"từ 1 đến {len(LY_THUYET)}")
        return r
    r = hoi("   Chọn (vd: 1 2; Enter = tất cả): ", list(range(1, len(LY_THUYET) + 1)), doi)
    ten = hoi("   Tên bài (Enter = Lý thuyết): ", "Lý thuyết")
    o = BaiLam()
    print("\n")
    tieu_de(o, ten, "XÂY DỰNG CÔNG THỨC VÀ THUẬT TOÁN")
    in_van_ban(o, [LY_THUYET[i - 1][1] for i in r])
    luu(o, ten)


def main():
    for luong in (sys.stdout, sys.stdin):
        try:
            luong.reconfigure(encoding="utf-8")
        except (AttributeError, ValueError):
            pass
    try:
        while True:
            print("\n" + "=" * 60)
            print("  MỐC TỐI ƯU, SƠ ĐỒ HORNER, ĐA THỨC TÍCH")
            print("=" * 60)
            print("  1. Tìm n mốc nội suy tối ưu trên [a, b]          (Câu 3)")
            print("  2. Horner: giá trị, chia cho x - c, đạo hàm      (Câu 4)")
            print("  3. Nhân đa thức với x - c                        (Câu 5a)")
            print("  4. Đa thức tích (x - x₀)(x - x₁)...(x - xₙ)      (Câu 5c)")
            print("  5. Xây dựng công thức, viết thuật toán")
            print("  0. Thoát")
            c = chon("  Chọn (Enter = 1): ", ["0", "1", "2", "3", "4", "5"], "1")
            if c == "0":
                break
            {"1": bai_moc, "2": bai_horner, "3": bai_nhan, "4": bai_tich, "5": bai_ly_thuyet}[c]()
    except (Thoat, KeyboardInterrupt):
        print("\nĐã thoát.")


if __name__ == "__main__":
    main()
