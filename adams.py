# -*- coding: utf-8 -*-
"""
PHƯƠNG PHÁP ADAMS: DỰ BÁO - HIỆU CHỈNH ABs-AMs, s = 2, 3, 4, 5
==============================================================
Cách chạy:   python adams.py
Không cần cài thêm thư viện, không cần file nào khác.

Làm được các dạng:
  1. Hệ phương trình vi phân cấp 1 (1, 2, 3 ẩn) với điều kiện đầu
  2. Phương trình vi phân cấp 2, cấp 3 với điều kiện đầu
  3. Xây dựng công thức ABs, AMs; viết thuật toán (câu hỏi lý thuyết)
"""
import csv
import math
import os
import re
import sys
from fractions import Fraction

# Quy ước ghép cặp. False: AMs dùng s + 1 mốc như slide (AB4 ghép AM4).
# Đổi thành True nếu cô ghép ABs với công thức AM dùng s mốc (AB4 ghép AM3, cùng cấp chính xác s).
AM_DUNG_S_MOC = False

# ======================================================================
# PHẦN 1. ĐỌC BIỂU THỨC f(t, x, y, z)
# ======================================================================
HAM = {"sin": math.sin, "cos": math.cos, "tan": math.tan, "cot": lambda a: 1 / math.tan(a),
       "exp": math.exp, "ln": math.log, "lg": math.log10, "log": math.log10, "sqrt": math.sqrt,
       "abs": abs, "arctan": math.atan, "arcsin": math.asin, "arccos": math.acos,
       "sinh": math.sinh, "cosh": math.cosh, "tanh": math.tanh}
HANG = {"pi": math.pi, "e": math.e}


class BieuThuc:
    """Đọc biểu thức viết tay, ví dụ 2xy - y^2, t + e^(-t), (50cos(10t) - 30y')/2."""

    def __init__(self, s, bien, doc_lap=None):
        self.bien, self.doc_lap = list(bien), doc_lap
        self.tk = self._tach(s)
        self.i = 0
        if not self.tk:
            raise ValueError("chưa nhập biểu thức")
        self.cay = self._tong()
        if self.i < len(self.tk):
            raise ValueError(f"không hiểu chỗ '{self.tk[self.i][1]}' trong biểu thức")
        self.ham = eval(compile("lambda " + ", ".join(f"v{i}" for i in range(len(self.bien)))
                                + ": " + self._ma(self.cay), "f", "eval"),
                        {"__builtins__": {}, "HAM": HAM})

    # --- tách từ
    def _tach(self, s):
        s = re.sub("[⁰¹²³⁴⁵⁶⁷⁸⁹]+", lambda m: "^" + m.group().translate(
            str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹", "0123456789")), s)
        for a, b in (("**", "^"), ("·", "*"), ("×", "*"), ("−", "-"), ("–", "-"), ("[", "("), ("]", ")"),
                     ("{", "("), ("}", ")"), ("’", "'"), ("′", "'"), ("″", "''"), ("”", "''"), ("“", "''"),
                     ('"', "''"), ("π", "pi"), ("√", "sqrt")):
            s = s.replace(a, b)
        s = re.sub(r"(?<=\d),(?=\d)", ".", s)
        tk, i = [], 0
        while i < len(s):
            c = s[i]
            if c.isspace():
                i += 1
                continue
            m = re.match(r"\d+(\.\d*)?|\.\d+", s[i:])
            if m:
                tk.append(("so", m.group()))
                i += m.end()
                continue
            if c in "+-*/^()":
                tk.append((c, c))
                i += 1
                continue
            ung = [("bien", b) for b in self.bien if s.startswith(b, i)]
            ung += [("ham", h) for h in HAM if s[i:i + len(h)].lower() == h]
            ung += [("hang", h) for h in HANG if s.startswith(h, i)]
            if not ung:
                raise ValueError(f"không hiểu '{s[i:i + 8]}'; các biến dùng được: {', '.join(self.bien)}")
            loai, ten = max(ung, key=lambda u: (len(u[1]), u[0] == "bien"))
            tk.append((loai, ten))
            i += len(ten)
        return tk

    def _xem(self, k=0):
        return self.tk[self.i + k][0] if self.i + k < len(self.tk) else None

    def _lay(self, loai=None):
        if self.i >= len(self.tk):
            raise ValueError("biểu thức chưa viết hết")
        t = self.tk[self.i]
        if loai and t[0] != loai:
            raise ValueError(f"thiếu dấu '{loai}'" if loai in "()" else f"không hiểu chỗ '{t[1]}'")
        self.i += 1
        return t

    # --- phân tích cú pháp
    def _tong(self):
        a = self._tich()
        while self._xem() in ("+", "-"):
            p = self._lay()[0]
            a = (p, a, self._tich())
        return a

    def _tich(self):
        a = self._dau()
        while True:
            t = self._xem()
            if t in ("*", "/"):
                self._lay()
                a = (t, a, self._dau())
            elif t in ("so", "bien", "ham", "hang", "("):
                a = ("*", a, self._mu())
            else:
                return a

    def _dau(self):
        if self._xem() == "-":
            self._lay()
            return ("neg", self._dau())
        if self._xem() == "+":
            self._lay()
            return self._dau()
        return self._mu()

    def _so_mu(self):
        if self._xem() == "-":
            self._lay()
            return ("neg", self._mu())
        return self._mu()

    def _mu(self):
        a = self._nguyen_to()
        if self._xem() == "^":
            self._lay()
            a = ("^", a, self._so_mu())
        return a

    def _nguyen_to(self):
        loai, ten = self._lay()
        if loai == "so":
            return ("so", ten)
        if loai == "hang":
            return ("hang", ten)
        if loai == "bien":
            # y(t) hiểu là y
            if ten != self.doc_lap and [self._xem(k) for k in range(3)] == ["(", "bien", ")"] \
                    and self.tk[self.i + 1][1] == self.doc_lap:
                self.i += 3
            return ("bien", ten)
        if loai == "(":
            a = self._tong()
            self._lay(")")
            return a
        if loai == "ham":
            mu_ = None
            if self._xem() == "^":          # sin^2(x)
                self._lay()
                mu_ = self._so_mu()
            if self._xem() == "(":
                self._lay()
                a = self._tong()
                self._lay(")")
            else:                           # cos 10t, sin x
                a = None
                while self._xem() in ("so", "hang", "bien"):
                    la_bien = self._xem() == "bien"
                    b = self._mu()
                    a = b if a is None else ("*", a, b)
                    if la_bien:
                        break
                if a is None:
                    raise ValueError(f"thiếu biến sau hàm {ten}, ví dụ {ten}({self.bien[0]})")
            a = ("ham", ten, a)
            return a if mu_ is None else ("^", a, mu_)
        raise ValueError(f"không hiểu chỗ '{ten}' trong biểu thức")

    # --- đổi ra mã Python và ra chữ
    def _ma(self, c):
        k = c[0]
        if k == "so":
            return f"({float(c[1])!r})"
        if k == "hang":
            return f"({HANG[c[1]]!r})"
        if k == "bien":
            return f"v{self.bien.index(c[1])}"
        if k == "neg":
            return f"(-{self._ma(c[1])})"
        if k == "ham":
            return f"HAM[{c[1]!r}]({self._ma(c[2])})"
        return f"({self._ma(c[1])}{'**' if k == '^' else k}{self._ma(c[2])})"

    def _chu(self, c):
        """(chuỗi, độ ưu tiên): 1 cộng trừ, 2 nhân chia, 3 lũy thừa, 4 đơn."""
        k = c[0]

        def ng(n, muc):
            s, p = self._chu(n)
            return s if p >= muc else f"({s})"
        if k in ("so", "hang", "bien"):
            return ("π" if c[1] == "pi" else c[1]), 4
        if k == "ham":
            return f"{c[1]}({self._chu(c[2])[0]})", 4
        if k == "neg":
            return "-" + ng(c[1], 2), 1
        if k == "^":
            if c[2][0] == "so" and c[2][1].isdigit():
                t = ng(c[1], 4)
                return t + mu(c[2][1]), 3
            return ng(c[1], 4) + "^" + ng(c[2], 4), 3
        if k == "+":
            return f"{ng(c[1], 1)} + {ng(c[2], 2)}", 1
        if k == "-":
            return f"{ng(c[1], 1)} - {ng(c[2], 2)}", 1
        if k == "*":
            return f"{ng(c[1], 2)}·{ng(c[2], 3 if c[2][0] == '/' else 2)}", 2
        return f"{ng(c[1], 2)}/{ng(c[2], 3)}", 2

    @property
    def chu(self):
        return self._chu(self.cay)[0]

    def doi_ten(self, ten):
        """Viết lại biểu thức với các ẩn mang tên mới (biến độc lập giữ nguyên)."""
        doi = dict(zip(self.bien[1:], ten))

        def di(c):
            if c[0] == "bien":
                return ("bien", doi.get(c[1], c[1]))
            return tuple(di(x) if isinstance(x, tuple) else x for x in c)
        return self._chu(di(self.cay))[0]

    def __call__(self, *v):
        try:
            r = self.ham(*v)
        except (ValueError, ZeroDivisionError, OverflowError):
            r = None
        if r is None or isinstance(r, complex) or not math.isfinite(r):
            raise ValueError(f"{self.chu} không tính được tại " +
                             ", ".join(f"{b} = {a:.6g}" for a, b in zip(v, self.bien)))
        return float(r)


# ======================================================================
# PHẦN 2. HỆ SỐ CỦA CÔNG THỨC ADAMS (tính bằng phân số chính xác)
# ======================================================================


def da_thuc_t(j):
    """Hệ số (bậc thấp trước) của t(t + 1)...(t + j - 1)."""
    p = [Fraction(1)]
    for r in range(j):
        q = [Fraction(0)] * (len(p) + 1)
        for i, c in enumerate(p):
            q[i + 1] += c
            q[i] += r * c
        p = q
    return p


def tich_phan(p, a, b):
    return sum(c * (Fraction(b) ** (i + 1) - Fraction(a) ** (i + 1)) / (i + 1) for i, c in enumerate(p))


def gamma(j, am):
    """gamma_j = (1/j!) * tích phân t(t+1)...(t+j-1) trên [0, 1] (AB) hoặc [-1, 0] (AM)."""
    return tich_phan(da_thuc_t(j), -1 if am else 0, 0 if am else 1) / math.factorial(j)


def he_so(so_moc, am):
    """Hệ số của f_(n-1), f_(n-2), ... (AB) hoặc f_n, f_(n-1), ... (AM), dùng so_moc mốc."""
    return [sum(gamma(j, am) * (-1) ** i * math.comb(j, i) for j in range(i, so_moc)) for i in range(so_moc)]


def buoc_am(s):
    """Số bước của công thức AM ghép với ABs."""
    return s - 1 if AM_DUNG_S_MOC else s


def mau_tu(b):
    """(mẫu số chung, các tử số)."""
    m = math.lcm(*(c.denominator for c in b))
    return m, [int(c * m) for c in b]


# ======================================================================
# PHẦN 3. GIẢI SỐ
# ======================================================================


def rk(bac, F, t, u, h):
    """Một bước Runge-Kutta. Trả về (u mới, [K1, K2, ...])."""
    def di(*cap):
        return [a + h * sum(c * k[i] for c, k in cap) for i, a in enumerate(u)]
    K1 = F(t, u)
    if bac == 2:
        K2 = F(t + h, di((1, K1)))
        return di((0.5, K1), (0.5, K2)), [K1, K2]
    K2 = F(t + h / 2, di((0.5, K1)))
    if bac == 3:
        K3 = F(t + h, di((-1, K1), (2, K2)))
        return di((1 / 6, K1), (4 / 6, K2), (1 / 6, K3)), [K1, K2, K3]
    K3 = F(t + h / 2, di((0.5, K2)))
    K4 = F(t + h, di((1, K3)))
    return di((1 / 6, K1), (2 / 6, K2), (2 / 6, K3), (1 / 6, K4)), [K1, K2, K3, K4]


def adams(F, t, u0, h, s, khoi_tao, K, eps):
    """Dự báo - hiệu chỉnh ABs-AM. t: danh sách mốc (số thực).
    khoi_tao: 2, 3, 4 (bậc Runge-Kutta) hoặc danh sách u_1, ..., u_(s-1) cho sẵn."""
    q, N, m = buoc_am(s), len(t) - 1, len(u0)
    ab, am = [float(c) for c in he_so(s, False)], [float(c) for c in he_so(q + 1, True)]
    U, Fv, KK, lap = [list(u0)], [F(t[0], u0)], [None], {}
    for n in range(1, min(s, N + 1)):
        if isinstance(khoi_tao, int):
            u, k = rk(khoi_tao, F, t[n - 1], U[-1], h)
        else:
            u, k = list(khoi_tao[n - 1]), None
        U.append(u)
        KK.append(k)
        Fv.append(F(t[n], u))
    for n in range(s, N + 1):
        du = [U[-1][i] + h * sum(c * Fv[n - 1 - j][i] for j, c in enumerate(ab)) for i in range(m)]
        goc = [U[-1][i] + h * sum(c * Fv[n - j][i] for j, c in enumerate(am) if j) for i in range(m)]
        ds, dsf = [du], []
        while True:
            dsf.append(F(t[n], ds[-1]))
            ds.append([goc[i] + h * am[0] * dsf[-1][i] for i in range(m)])
            lech = max(abs(a - b) for a, b in zip(ds[-1], ds[-2]))
            if eps is None and len(ds) > K:
                break
            if eps is not None and lech < eps:
                break
            if len(ds) > 60:
                raise ValueError(f"phép lặp hiệu chỉnh không hội tụ tại bước n = {n}; cần giảm h")
        U.append(ds[-1])
        Fv.append(F(t[n], ds[-1]))
        lap[n] = (ds, dsf)
    return dict(U=U, F=Fv, KK=KK, lap=lap, s=s, q=q)


def nghiem_doi_chieu(F, t, u0, h, chia=20):
    """Nghiệm tham chiếu: RK4 với bước h/chia, lấy tại các mốc t_n."""
    U, u = [list(u0)], list(u0)
    for n in range(len(t) - 1):
        for k in range(chia):
            u = rk(4, F, t[n] + k * h / chia, u, h / chia)[0]
        U.append(u)
    return U


# ======================================================================
# PHẦN 4. ĐỊNH DẠNG SỐ, BẢNG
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
# PHẦN 5. XÂY DỰNG CÔNG THỨC VÀ THUẬT TOÁN (viết vào bài thi)
# ======================================================================
TREN = str.maketrans("0123456789-+=()nksKij", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺⁼⁽⁾ⁿᵏˢᴷⁱʲ")
DUOI = str.maketrans("0123456789-+nksij", "₀₁₂₃₄₅₆₇₈₉₋₊ₙₖₛᵢⱼ")


def tr(s):
    return str(s).translate(TREN)


def du(s):
    return str(s).translate(DUOI)


def ps(v):
    """Phân số dạng chữ."""
    v = Fraction(v)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def ds_ps(v):
    """Phân số có ngoặc nếu âm."""
    return f"({ps(v)})" if v < 0 else ps(v)


def chi_so(i, goc="n"):
    return du(goc) if i == 0 else du(f"{goc}-{i}")


def tong_f(b, dau, ten="f", sao=""):
    """Viết (tử số f_n + ...) với các hệ số nguyên b; sao: kí hiệu trên của f_n."""
    s = ""
    for i, c in enumerate(b):
        t = ("" if abs(c) == 1 else str(abs(c))) + ten + chi_so(i + dau) + (sao if i + dau == 0 else "")
        s += (("-" if c < 0 else "") if not s else (" - " if c < 0 else " + ")) + t
    return s


def cong_thuc(b, dau, ten="f", sao=""):
    m, tu = mau_tu(b)
    return f"(h/{m})·({tong_f(tu, dau, ten, sao)})"


def da_thuc_chu(p, bien):
    s = ""
    for i in range(len(p) - 1, -1, -1):
        if p[i]:
            t = "" if i == 0 else bien if i == 1 else bien + tr(i)
            s += (" + " if s else "") + (t if p[i] == 1 and t else ps(p[i]) + t)
    return s


def tich_chu(j, bien):
    if j == 0:
        return "1"
    t = bien + "".join(f"({bien} + {r})" for r in range(1, j))
    p = da_thuc_chu(da_thuc_t(j), bien)
    return t if j == 1 else f"{t} = {p}"


def ten_am(s):
    return f"AM{buoc_am(s)}"


def ten_cap(s):
    return f"AB{s}-{ten_am(s)}"


def in_xay_dung(o, ds_s, xb="x"):
    """Trình bày cách xây dựng ABs, AMs và công thức dự báo - hiệu chỉnh."""
    b = "t" if xb != "t" else "τ"
    S = max(ds_s)
    Q = max(buoc_am(s) for s in ds_s)
    o()
    o("  1) PHƯƠNG TRÌNH TÍCH PHÂN")
    o()
    o(f"     Chia [{xb}₀, X] bởi các mốc {xb}ₙ = {xb}₀ + nh, kí hiệu yₙ ≈ y({xb}ₙ), fₙ = f({xb}ₙ, yₙ).".replace(
        "X]", "T]" if xb == "t" else "X]"))
    o(f"     Tích phân hai vế của y' = f({xb}, y) trên đoạn [{xb}ₙ₋₁, {xb}ₙ]:")
    o(f"          y({xb}ₙ) = y({xb}ₙ₋₁) + ∫ f({xb}, y({xb})) d{xb},    cận từ {xb}ₙ₋₁ đến {xb}ₙ")
    o(f"     Xấp xỉ f({xb}, y({xb})) bằng đa thức nội suy Newton lùi rồi tính tích phân của đa thức đó.")
    o("     Công thức vẫn đúng khi y, f là vectơ (hệ phương trình): áp dụng cho từng thành phần.")

    # ----- AB
    o()
    o("  2) CÔNG THỨC ADAMS-BASHFORTH s BƯỚC (ABs): công thức hiện, Adams ngoại suy")
    o()
    o(f"     Lấy đa thức nội suy bậc s - 1 qua s mốc ({xb}ₙ₋ₛ, fₙ₋ₛ), ..., ({xb}ₙ₋₂, fₙ₋₂), ({xb}ₙ₋₁, fₙ₋₁).")
    o(f"     Đặt {xb} = {xb}ₙ₋₁ + {b}h, theo công thức Newton lùi, mốc cách đều:")
    o(f"          Pₛ₋₁({b}) = fₙ₋₁ + ∇fₙ₋₁·{b} + (∇²fₙ₋₁/2!)·{b}({b} + 1) + (∇³fₙ₋₁/3!)·{b}({b} + 1)({b} + 2) + ...")
    o(f"                    + (∇ˢ⁻¹fₙ₋₁/(s - 1)!)·{b}({b} + 1)...({b} + s - 2)")
    o(f"     Khi {xb} đi từ {xb}ₙ₋₁ đến {xb}ₙ thì {b} đi từ 0 đến 1 và d{xb} = h·d{b}. Do đó")
    o(f"          yₙ = yₙ₋₁ + h·∫₀¹ Pₛ₋₁({b}) d{b} = yₙ₋₁ + h·[γ₀fₙ₋₁ + γ₁∇fₙ₋₁ + γ₂∇²fₙ₋₁ + ... + γₛ₋₁∇ˢ⁻¹fₙ₋₁]")
    o(f"     trong đó   γ₀ = 1,   γⱼ = (1/j!)·∫₀¹ {b}({b} + 1)...({b} + j - 1) d{b}:")
    o()
    in_bang_gamma(o, S, False, b)
    o()
    o("     Khai triển sai phân lùi  ∇ʲfₙ₋₁ = Σᵢ (-1)ⁱ·C(j, i)·fₙ₋₁₋ᵢ :")
    in_sai_phan(o, S, 1)
    o()
    o("     Nhân ∇ʲfₙ₋₁ với γⱼ rồi xếp theo từng fₙ₋₁, fₙ₋₂, ...:")
    o()
    in_bang_gop(o, S, False)
    o()
    o("     Công thức ABs là tổng của s hàng đầu (j = 0, 1, ..., s - 1):")
    in_cong_hang(o, [(s, s, f"AB{s}") for s in ds_s], False)
    o()
    for s in ds_s:
        o(f"       AB{s}:  yₙ = yₙ₋₁ + {cong_thuc(he_so(s, False), 1)}")
    o()
    o("     Sai số địa phương của ABs:  γₛ·hˢ⁺¹·y⁽ˢ⁺¹⁾(ξ), nên ABs có cấp chính xác s.")
    o("     Hằng số γₛ:  " + ",   ".join(f"AB{s}: {ps(gamma(s, False))}" for s in ds_s))

    # ----- AM
    o()
    o("  3) CÔNG THỨC ADAMS-MOULTON (AM): công thức ẩn, Adams nội suy")
    o()
    if AM_DUNG_S_MOC:
        o(f"     Lấy đa thức nội suy bậc s - 1 qua s mốc ({xb}ₙ₋ₛ₊₁, fₙ₋ₛ₊₁), ..., ({xb}ₙ₋₁, fₙ₋₁), ({xb}ₙ, fₙ).")
        cuoi, cuoi_g = f"(∇ˢ⁻¹fₙ/(s - 1)!)·{b}({b} + 1)...({b} + s - 2)", "γ*ₛ₋₁∇ˢ⁻¹fₙ"
    else:
        o(f"     AMs: lấy đa thức nội suy bậc s qua s + 1 mốc ({xb}ₙ₋ₛ, fₙ₋ₛ), ..., ({xb}ₙ₋₁, fₙ₋₁), ({xb}ₙ, fₙ).")
        cuoi, cuoi_g = f"(∇ˢfₙ/s!)·{b}({b} + 1)...({b} + s - 1)", "γ*ₛ∇ˢfₙ"
    o(f"     Đặt {xb} = {xb}ₙ + {b}h:")
    o(f"          P({b}) = fₙ + ∇fₙ·{b} + (∇²fₙ/2!)·{b}({b} + 1) + (∇³fₙ/3!)·{b}({b} + 1)({b} + 2) + ...")
    o(f"                 + {cuoi}")
    o(f"     Khi {xb} đi từ {xb}ₙ₋₁ đến {xb}ₙ thì {b} đi từ -1 đến 0. Do đó")
    o(f"          yₙ = yₙ₋₁ + h·∫₋₁⁰ P({b}) d{b} = yₙ₋₁ + h·[γ*₀fₙ + γ*₁∇fₙ + γ*₂∇²fₙ + ... + {cuoi_g}]")
    o(f"     trong đó   γ*₀ = 1,   γ*ⱼ = (1/j!)·∫₋₁⁰ {b}({b} + 1)...({b} + j - 1) d{b}:")
    o()
    in_bang_gamma(o, Q + 1, True, b)
    o()
    o("     Khai triển  ∇ʲfₙ = Σᵢ (-1)ⁱ·C(j, i)·fₙ₋ᵢ, nhân với γ*ⱼ rồi xếp theo từng fₙ, fₙ₋₁, ...:")
    o()
    in_bang_gop(o, Q + 1, True)
    o()
    o("     Công thức AMs là tổng của " + ("s hàng đầu (j = 0, 1, ..., s - 1):" if AM_DUNG_S_MOC
                                             else "s + 1 hàng đầu (j = 0, 1, ..., s):"))
    in_cong_hang(o, [(buoc_am(s), buoc_am(s) + 1, ten_am(s)) for s in ds_s], True)
    o()
    for s in ds_s:
        o(f"       {ten_am(s)}:  yₙ = yₙ₋₁ + {cong_thuc(he_so(buoc_am(s) + 1, True), 0)}")
    o()
    if AM_DUNG_S_MOC:
        o("     Sai số địa phương:  γ*ₛ·hˢ⁺¹·y⁽ˢ⁺¹⁾(ξ), nên cấp chính xác là s.")
    else:
        o("     Sai số địa phương của AMs:  γ*ₛ₊₁·hˢ⁺²·y⁽ˢ⁺²⁾(ξ), nên AMs có cấp chính xác s + 1.")
        o("     Hằng số γ*ₛ₊₁:  " + ",   ".join(f"AM{s}: {ps(gamma(s + 1, True))}" for s in ds_s))
    o("     Vế phải chứa fₙ = f(" + xb + "ₙ, yₙ) với yₙ chưa biết, nên đây là công thức ẩn.")

    # ----- dự báo hiệu chỉnh
    o()
    o("  4) CÔNG THỨC DỰ BÁO - HIỆU CHỈNH")
    o()
    o("     Dùng công thức hiện ABs để DỰ BÁO yₙ⁽⁰⁾, thay vào vế phải của công thức ẩn AM để HIỆU CHỈNH:")
    for s in ds_s:
        o()
        o(f"       {ten_cap(s)}  (n = {s}, {s + 1}, ...; cần {s} giá trị đầu y₀" +
          (", y₁)" if s == 2 else ", y₁, y₂)" if s == 3 else f", ..., y{cs(s - 1)})"))
        o(f"         Dự báo     :  yₙ⁽⁰⁾   = yₙ₋₁ + {cong_thuc(he_so(s, False), 1)}")
        o(f"         Tính       :  fₙ⁽ᵏ⁾   = f({xb}ₙ, yₙ⁽ᵏ⁾)")
        o(f"         Hiệu chỉnh :  yₙ⁽ᵏ⁺¹⁾ = yₙ₋₁ + {cong_thuc(he_so(buoc_am(s) + 1, True), 0, sao='⁽ᵏ⁾')},"
          "   k = 0, 1, ...")
    o()
    o("     Dừng sau K lần hiệu chỉnh cho trước (thường K = 1), hoặc khi |yₙ⁽ᵏ⁺¹⁾ - yₙ⁽ᵏ⁾| < ε.")


def in_bang_gamma(o, so_hang, am, b):
    g, can = ("γ*ⱼ", "∫₋₁⁰") if am else ("γⱼ", "∫₀¹")
    hang = []
    for j in range(so_hang):
        I = tich_phan(da_thuc_t(j), -1 if am else 0, 0 if am else 1)
        hang.append([j, tich_chu(j, b), ps(I), math.factorial(j), ps(gamma(j, am))])
    w = max(len(r[1]) for r in hang)
    for r in hang:
        r[1] = r[1].ljust(w)
    o(thut(bang(["j", f"{b}({b} + 1)...({b} + j - 1)", can, "j!", g], hang)))


def in_sai_phan(o, so_hang, dau):
    f0 = "f" + chi_so(dau)
    for j in range(so_hang):
        b = [(-1) ** i * math.comb(j, i) for i in range(j + 1)]
        t = "" if j == 0 else "∇" if j == 1 else "∇" + tr(j)
        o(f"          {(t + f0).ljust(8)} = {tong_f(b, dau)}")


def in_bang_gop(o, so_hang, am):
    dau = 0 if am else 1
    td = ["j", "γ*ⱼ" if am else "γⱼ"] + ["f" + chi_so(i + dau) for i in range(so_hang)]
    hang = []
    for j in range(so_hang):
        g = gamma(j, am)
        hang.append([j, ps(g)] + [ps(g * (-1) ** i * math.comb(j, i)) if i <= j else ""
                                  for i in range(so_hang)])
    o(thut(bang(td, hang, cot_dau=2)))


def in_cong_hang(o, ds, am):
    """In phép cộng cột của công thức đầu tiên làm ví dụ, còn lại chỉ in kết quả."""
    dau = 0 if am else 1
    _, so_moc, ten = ds[0]
    o(f"     Ví dụ {ten}:")
    for i in range(so_moc):
        ct = [gamma(j, am) * (-1) ** i * math.comb(j, i) for j in range(i, so_moc)]
        s = ps(ct[0]) + "".join((" - " if v < 0 else " + ") + ps(abs(v)) for v in ct[1:])
        kq = sum(ct)
        o(f"          hệ số của {('f' + chi_so(i + dau)).ljust(5)}: {s}" + (f" = {ps(kq)}" if len(ct) > 1 else ""))
    hang = []
    for _, m, t in ds:
        hang.append([t] + [ps(v) for v in he_so(m, am)] + [""] * (max(d[1] for d in ds) - m))
    if len(ds) > 1:
        o("     Tương tự, cộng theo từng cột:")
        o()
        o(thut(bang(["công thức"] + ["f" + chi_so(i + dau) for i in range(max(d[1] for d in ds))], hang)))


def thut(s, k=5):
    return "\n".join(" " * k + d for d in s.split("\n"))


def in_cong_thuc_gon(o, ds_s, xb):
    for s in ds_s:
        o()
        o(f"  {ten_cap(s)}:")
        o(f"     Dự báo (AB{s})     :  yₙ⁽⁰⁾   = yₙ₋₁ + {cong_thuc(he_so(s, False), 1)}")
        o(f"     Tính            :  fₙ⁽ᵏ⁾   = f({xb}ₙ, yₙ⁽ᵏ⁾)")
        o(f"     Hiệu chỉnh ({ten_am(s)}) :  yₙ⁽ᵏ⁺¹⁾ = yₙ₋₁ + "
          f"{cong_thuc(he_so(buoc_am(s) + 1, True), 0, sao='⁽ᵏ⁾')}")


TT_RK4 = """\
        K₁ := F(tₙ₋₁, uₙ₋₁);                      K₂ := F(tₙ₋₁ + h/2, uₙ₋₁ + (h/2)K₁)
        K₃ := F(tₙ₋₁ + h/2, uₙ₋₁ + (h/2)K₂);      K₄ := F(tₙ₋₁ + h, uₙ₋₁ + hK₃)
        uₙ := uₙ₋₁ + (h/6)(K₁ + 2K₂ + 2K₃ + K₄);  Fₙ := F(tₙ, uₙ)"""


def bang_he_so(ds_s):
    S = max(ds_s)
    Q = max(buoc_am(s) for s in ds_s) + 1

    def hang(s, so_moc, am, ten):
        m, t = mau_tu(he_so(so_moc, am))
        return [s, ten, m] + t
    a = bang(["s", "", "M"] + [f"b{cs(i + 1)}" for i in range(S)],
             [hang(s, s, False, f"AB{s}") + [""] * (S - s) for s in ds_s], cot_dau=3)
    c = bang(["s", "", "M*"] + [f"b*{cs(i)}" for i in range(Q)],
             [hang(s, buoc_am(s) + 1, True, ten_am(s)) + [""] * (Q - buoc_am(s) - 1) for s in ds_s], cot_dau=3)
    return a, c


def in_thuat_toan(o, loai, ds_s):
    """loai: 1 (hệ phương trình cấp 1) hoặc 2 (phương trình cấp cao)."""
    a, c = bang_he_so(ds_s)
    q = "s - 1" if AM_DUNG_S_MOC else "s"
    qs = "ₙ₋ₛ₊₁" if AM_DUNG_S_MOC else "ₙ₋ₛ"
    bq = "b*ₛ₋₁" if AM_DUNG_S_MOC else "b*ₛ"
    o()
    if loai == 1:
        o("  THUẬT TOÁN: GIẢI BÀI TOÁN 1 (HỆ PHƯƠNG TRÌNH VI PHÂN CẤP 1, TỪ 1 ĐẾN 3 CHIỀU)")
        o("  BẰNG CÔNG THỨC DỰ BÁO - HIỆU CHỈNH ABs-AMs, s = 2, 3, 4, 5")
        o()
        o("  Bài toán:  x' = f(t, x, y, z),  y' = g(t, x, y, z),  z' = η(t, x, y, z),  t ∈ [t₀, T],")
        o("             x(t₀) = x₀,  y(t₀) = y₀,  z(t₀) = z₀.   (1 chiều: chỉ có x; 2 chiều: chỉ có x, y)")
        o()
        o("  Input : các hàm f, g, η;  t₀, T;  x₀, y₀, z₀;  bước h;  s ∈ {2, 3, 4, 5};")
        o("          số lần hiệu chỉnh K ≥ 1 (hoặc sai số ε).")
        o("  Output: bảng (tₙ, xₙ, yₙ, zₙ), n = 0, 1, ..., N.")
        o()
        o("  Bước 1. Viết dạng vectơ:  u = (x, y, z)ᵗ,  F(t, u) = (f(t, u), g(t, u), η(t, u))ᵗ.")
        o("          N := (T - t₀)/h;   tₙ := t₀ + nh, n = 0, ..., N;   u₀ := (x₀, y₀, z₀)ᵗ;   F₀ := F(t₀, u₀).")
    else:
        o("  THUẬT TOÁN: GIẢI BÀI TOÁN 2 (PHƯƠNG TRÌNH VI PHÂN CẤP CAO, ĐẾN CẤP 3)")
        o("  BẰNG CÔNG THỨC DỰ BÁO - HIỆU CHỈNH ABs-AMs, s = 2, 3, 4, 5")
        o()
        o("  Bài toán:  y⁽ᵏ⁺¹⁾ = f(t, y, y', ..., y⁽ᵏ⁾),  t ∈ [t₀, T],  y(t₀) = y₀,₀,  ...,  y⁽ᵏ⁾(t₀) = y₀,ₖ.")
        o()
        o("  Input : hàm f;  k (k + 1 ≤ 3);  t₀, T;  y₀,₀, ..., y₀,ₖ;  bước h;  s ∈ {2, 3, 4, 5};")
        o("          số lần hiệu chỉnh K ≥ 1 (hoặc sai số ε).")
        o("  Output: bảng (tₙ, yₙ), kèm y'ₙ, ..., y⁽ᵏ⁾ₙ, n = 0, 1, ..., N.")
        o()
        o("  Bước 1. Đưa về hệ phương trình cấp 1: đặt z₁ = y, z₂ = y', ..., zₖ₊₁ = y⁽ᵏ⁾ thì")
        o("              z₁' = z₂,   z₂' = z₃,   ...,   zₖ' = zₖ₊₁,   zₖ₊₁' = f(t, z₁, z₂, ..., zₖ₊₁)")
        o("          Tức là u' = F(t, u) với u = (z₁, ..., zₖ₊₁)ᵗ, F(t, u) = (z₂, z₃, ..., zₖ₊₁, f(t, u))ᵗ.")
        o("          Riêng cấp 3 (k = 2):  F(t, u) = (z₂, z₃, f(t, z₁, z₂, z₃))ᵗ.")
        o("          N := (T - t₀)/h;   tₙ := t₀ + nh;   u₀ := (y₀,₀, y₀,₁, ..., y₀,ₖ)ᵗ;   F₀ := F(t₀, u₀).")
    o("  Bước 2. Tính s - 1 giá trị đầu u₁, ..., uₛ₋₁ bằng công thức RK4:")
    o("          với n = 1, ..., s - 1:")
    o("\n".join("      " + d for d in TT_RK4.split("\n")).replace("      " * 1 + "        K", "              K")
      .replace("              u", "              u"))
    o("  Bước 3. Lấy các hệ số của ABs và AMs theo s trong hai bảng cuối thuật toán.")
    o("          Với n = s, s + 1, ..., N:")
    o("    3.1.  Dự báo:       uₙ⁽⁰⁾ := uₙ₋₁ + (h/M)·(b₁Fₙ₋₁ + b₂Fₙ₋₂ + ... + bₛFₙ₋ₛ)")
    o(f"    3.2.  Phần cố định: G := uₙ₋₁ + (h/M*)·(b*₁Fₙ₋₁ + b*₂Fₙ₋₂ + ... + {bq}F{qs})")
    o("    3.3.  Hiệu chỉnh:   với j = 0, 1, ..., K - 1:")
    o("                          uₙ⁽ʲ⁺¹⁾ := G + (h/M*)·b*₀·F(tₙ, uₙ⁽ʲ⁾)")
    o("                        (nếu dùng ε: lặp đến khi max|uₙ⁽ʲ⁺¹⁾ - uₙ⁽ʲ⁾| < ε)")
    o("    3.4.  uₙ := giá trị hiệu chỉnh cuối cùng;   Fₙ := F(tₙ, uₙ).")
    if loai == 1:
        o("  Bước 4. Xuất tₙ và uₙ = (xₙ, yₙ, zₙ)ᵗ, n = 0, 1, ..., N.")
    else:
        o("  Bước 4. Xuất tₙ và yₙ = thành phần thứ nhất của uₙ, n = 0, 1, ..., N.")
    o()
    o("  Hệ số của công thức dự báo ABs:")
    o(thut(a, 2))
    o(f"  Hệ số của công thức hiệu chỉnh AM ({q} bước):")
    o(thut(c, 2))


# ======================================================================
# PHẦN 6. TRÌNH BÀY LỜI GIẢI
# ======================================================================
TEN_RK = {2: "RK2", 3: "RK3", 4: "RK4"}
CT_RK = {2: ["K₁ = F(tₙ, uₙ);   K₂ = F(tₙ + h, uₙ + hK₁)", "uₙ₊₁ = uₙ + (h/2)(K₁ + K₂)"],
         3: ["K₁ = F(tₙ, uₙ);   K₂ = F(tₙ + h/2, uₙ + (h/2)K₁);   K₃ = F(tₙ + h, uₙ - hK₁ + 2hK₂)",
             "uₙ₊₁ = uₙ + (h/6)(K₁ + 4K₂ + K₃)"],
         4: ["K₁ = F(tₙ, uₙ);                       K₂ = F(tₙ + h/2, uₙ + (h/2)K₁)",
             "K₃ = F(tₙ + h/2, uₙ + (h/2)K₂);        K₄ = F(tₙ + h, uₙ + hK₃)",
             "uₙ₊₁ = uₙ + (h/6)(K₁ + 2K₂ + 2K₃ + K₄)"]}


class BaiToan:
    """loai 1: hệ cấp 1;  loai 2: phương trình cấp cao."""

    def __init__(self, loai, tb, an, bt, t0, T, h, N, u0, dung=None):
        self.loai, self.tb, self.an, self.bt = loai, tb, an, bt
        self.t0, self.T, self.h, self.N, self.u0, self.dung = t0, T, h, N, u0, dung
        self.m = len(an)
        self.t = [t0 + n * h for n in range(N + 1)]
        self.tf = [float(v) for v in self.t]
        if loai == 2:
            self.ten_f = an[1:] + ["f"]
        else:
            self.ten_f = ["f"] if self.m == 1 else ["f", "g", "η"][:self.m] if self.m <= 3 else \
                [f"f{cs(i + 1)}" for i in range(self.m)]

    def F(self, t, u):
        if self.loai == 1:
            return [b(t, *u) for b in self.bt]
        return list(u[1:]) + [self.bt[0](t, *u)]

    def bien(self):
        return ", ".join([self.tb] + self.an)


def chon_hang(N, s_max, cach):
    if cach <= 1:
        return list(range(N + 1))
    r = set(range(0, N + 1, cach)) | {N} | set(range(0, min(s_max, N) + 1))
    return sorted(r)


def in_de(o, B, ds_s, khoi_tao, K, eps):
    if B.loai == 1:
        w = max(len(f"{a}' = {b.chu}") for a, b in zip(B.an, B.bt))
        for a, b, u in zip(B.an, B.bt, B.u0):
            o(f"    {f'{a}' + chr(39) + ' = ' + b.chu:<{w}} ,    {a}({chinh_xac(B.t0)}) = {chinh_xac(u)}")
    else:
        y = B.an[0]
        o(f"    {y}{chr(39) * B.m} = {B.bt[0].chu}")
        o("    " + ",   ".join(f"{a}({chinh_xac(B.t0)}) = {chinh_xac(u)}" for a, u in zip(B.an, B.u0)))
    o(f"    {B.tb} ∈ [{chinh_xac(B.t0)}; {chinh_xac(B.T)}],   bước h = {chinh_xac(B.h)}")


def in_ky_hieu(o, B, K, eps):
    t = B.tb
    o()
    o(f"  {t}ₙ = {t}₀ + nh        : các mốc, n = 0, 1, ..., N")
    o(f"  {'ₙ, '.join(B.an)}ₙ".ljust(22) + f": giá trị gần đúng của nghiệm tại {t}ₙ")
    if B.loai == 1:
        o(f"  {'ₙ, '.join(B.ten_f)}ₙ".ljust(22) + f": giá trị vế phải tại {t}ₙ, ví dụ fₙ = f({t}ₙ, "
          + ", ".join(a + "ₙ" for a in B.an) + ")")
    else:
        o("  fₙ                  : giá trị vế phải, fₙ = f(" + t + "ₙ, " + ", ".join(a + "ₙ" for a in B.an) + ")")
    o("  Kí hiệu trên ⁽⁰⁾     : giá trị DỰ BÁO;   ⁽ᵏ⁾ : giá trị sau k lần HIỆU CHỈNH")
    o("  ABs                 : công thức Adams-Bashforth s bước (hiện, dùng để dự báo)")
    o("  AMs                 : công thức Adams-Moulton (ẩn, dùng để hiệu chỉnh)")
    o("  ∇ʲfₙ                : sai phân lùi cấp j, ∇fₙ = fₙ - fₙ₋₁, ∇ʲfₙ = ∇ʲ⁻¹fₙ - ∇ʲ⁻¹fₙ₋₁")


def thay_so(h, b, gt):
    """Viết (h/M)·(b1·v1 + b2·v2 ...) bằng số."""
    m, tu = mau_tu(b)
    s = ""
    for c, v in zip(tu, gt):
        s += (("-" if c < 0 else "") if not s else (" - " if c < 0 else " + "))
        s += ("" if abs(c) == 1 else f"{abs(c)}·") + ngoac_so(v)
    return f"({chinh_xac(h)}/{m})·[{s}]"


def ngoac_so(v):
    s = so(v)
    return f"({s})" if v < 0 or "·" in s else s


def in_cong_thuc_he(o, B, s):
    ab, am = he_so(s, False), he_so(buoc_am(s) + 1, True)
    o(f"  Dự báo (AB{s}):")
    for a, f in zip(B.an, B.ten_f):
        o(f"      {a}ₙ⁽⁰⁾ = {a}ₙ₋₁ + {cong_thuc(ab, 1, f)}")
    o(f"  Hiệu chỉnh ({ten_am(s)}), k = 0, 1, ...:")
    for a, f in zip(B.an, B.ten_f):
        o(f"      {a}ₙ⁽ᵏ⁺¹⁾ = {a}ₙ₋₁ + {cong_thuc(am, 0, f, '⁽ᵏ⁾')}")


def in_mot_buoc(o, B, R, n, K, eps):
    """Thay số chi tiết cho bước đầu tiên n = s."""
    s, q = R["s"], R["q"]
    ab, am = he_so(s, False), he_so(q + 1, True)
    U, Fv = R["U"], R["F"]
    ds, dsf = R["lap"][n]
    o(f"  Tính chi tiết bước n = {n}, {B.tb}{cs(n)} = {chinh_xac(B.t[n])}:")
    o("    Dự báo:")
    for i, a in enumerate(B.an):
        o(f"      {a}{cs(n)}⁽⁰⁾ = {so(U[n - 1][i])} + {thay_so(B.h, ab, [Fv[n - 1 - j][i] for j in range(s)])}"
          f" = {so(ds[0][i])}")
    for k in range(len(ds) - 1):
        if k == 2:
            o(f"    ... (tiếp tục đến lần hiệu chỉnh thứ {len(ds) - 1})")
            break
        tv = ", ".join([chinh_xac(B.t[n])] + [so(v) for v in ds[k]])
        o("    Tính vế phải tại giá trị " + ("dự báo:" if k == 0 else f"hiệu chỉnh lần {k}:"))
        for i, f in enumerate(B.ten_f):
            if B.loai == 1 or i == B.m - 1:
                o(f"      {f}{cs(n)}⁽{mu(k)}⁾ = {f}({tv}) = {so(dsf[k][i])}")
        o("    Hiệu chỉnh" + (f" lần {k + 1}:" if len(ds) > 2 else ":"))
        for i, a in enumerate(B.an):
            gt = [dsf[k][i]] + [Fv[n - j][i] for j in range(1, q + 1)]
            o(f"      {a}{cs(n)}⁽{mu(k + 1)}⁾ = {so(U[n - 1][i])} + {thay_so(B.h, am, gt)} = {so(ds[k + 1][i])}")
    for i, f in enumerate(B.ten_f):
        if B.loai == 1 or i == B.m - 1:
            tv = ", ".join([chinh_xac(B.t[n])] + [so(v) for v in U[n]])
            o(f"    Lấy {', '.join(a + cs(n) for a in B.an)} là giá trị hiệu chỉnh cuối, tính lại "
              f"{f}{cs(n)} = {f}({tv}) = {so(Fv[n][i])}" if i == (0 if B.loai == 1 else B.m - 1) else
              f"      {f}{cs(n)} = {f}({tv}) = {so(Fv[n][i])}")


def in_bang_buoc(o, B, R, hang_in, eps):
    s = R["s"]
    f_in = [i for i in range(B.m) if B.loai == 1 or i == B.m - 1]
    td = ["n", f"{B.tb}ₙ"] + [f"{a}ₙ⁽⁰⁾" for a in B.an] + [f"{B.ten_f[i]}ₙ⁽⁰⁾" for i in f_in]
    td += [f"{a}ₙ" for a in B.an] + [f"{B.ten_f[i]}ₙ" for i in f_in]
    if eps is not None:
        td.insert(2, "số lần hc")
    hang = []
    for n in hang_in:
        r = [n, chinh_xac(B.t[n])]
        if n < s:
            if eps is not None:
                r.append("")
            r += [""] * (B.m + len(f_in))
        else:
            ds, dsf = R["lap"][n]
            if eps is not None:
                r.append(len(ds) - 1)
            r += [so(v) for v in ds[0]] + [so(dsf[0][i]) for i in f_in]
        r += [so(v) for v in R["U"][n]] + [so(R["F"][n][i]) for i in f_in]
        hang.append(r)
    o(bang(td, hang, cot_dau=2))


def giai(o, ten, B, ds_s, khoi_tao, K, eps, co_ct, co_tt, cach):
    t = B.tb
    S = max(ds_s)
    KQ = {}
    for s in ds_s:
        KQ[s] = adams(B.F, B.tf, [float(v) for v in B.u0], float(B.h), s,
                      khoi_tao if isinstance(khoi_tao, int) else khoi_tao[:s - 1], K, eps)
    try:
        TC = nghiem_doi_chieu(B.F, B.tf, [float(v) for v in B.u0], float(B.h))
    except ValueError:
        TC = None
    chinh = None
    if B.dung:
        chinh = [[b(v) for b in B.dung] for v in B.tf]
    hang_in = chon_hang(B.N, S, cach)

    o("═" * 78)
    o(f"{ten.upper()}: GIẢI BÀI TOÁN CAUCHY BẰNG CÔNG THỨC DỰ BÁO - HIỆU CHỈNH "
      + ", ".join(ten_cap(s) for s in ds_s))
    o("═" * 78)
    o()
    o("Cho bài toán:")
    o()
    in_de(o, B, ds_s, khoi_tao, K, eps)
    o()
    o("Yêu cầu: tìm nghiệm số bằng công thức dự báo - hiệu chỉnh " + ", ".join(ten_cap(s) for s in ds_s) + ".")
    o.muc("I. KÍ HIỆU")
    in_ky_hieu(o, B, K, eps)
    o.muc("II. " + ("XÂY DỰNG CÔNG THỨC ABs, AMs VÀ CÔNG THỨC DỰ BÁO - HIỆU CHỈNH" if co_ct
                    else "CÔNG THỨC DỰ BÁO - HIỆU CHỈNH"))
    (in_xay_dung if co_ct else in_cong_thuc_gon)(o, ds_s, t)
    muc = "III"
    if co_tt:
        o.muc("III. THUẬT TOÁN")
        in_thuat_toan(o, B.loai, ds_s)
        muc = "IV"
    o.muc(f"{muc}. LỜI GIẢI CHI TIẾT")

    # --- Bước 1
    b = 1
    if B.loai == 2:
        o.y(f"Bước {b}. Đưa về hệ phương trình vi phân cấp 1")
        an_u = [f"z{cs(i + 1)}" for i in range(B.m)]
        o("  Đặt " + ", ".join(f"{u} = {a}" for u, a in zip(an_u, B.an)) + ". Bài toán trở thành:")
        for i in range(B.m):
            vp = f"{an_u[i + 1]}" if i < B.m - 1 else f"f({t}, {', '.join(an_u)}) = {B.bt[0].doi_ten(an_u)}"
            o(f"      {an_u[i]}' = {vp},    {an_u[i]}({chinh_xac(B.t0)}) = {chinh_xac(B.u0[i])}")
        o("  Áp dụng công thức cho từng thành phần. Để dễ theo dõi, dưới đây viết luôn "
          + ", ".join(B.an) + " thay cho " + ", ".join(an_u) + ".")
        b += 1
    o.y(f"Bước {b}. Chia lưới và chọn công thức tính các giá trị đầu")
    o(f"  N = ({chinh_xac(B.T)} - {ngoac(B.t0)})/{chinh_xac(B.h)} = {B.N};   {t}ₙ = {chinh_xac(B.t0)} + {chinh_xac(B.h)}n, "
      f"n = 0, 1, ..., {B.N}.")
    o(f"  Công thức s bước cần s giá trị đầu. Đã có giá trị tại {t}₀, cần tính thêm {S - 1} giá trị"
      + (f" (dùng cho s lớn nhất là {S}; s nhỏ hơn thì dùng ít hơn)." if len(ds_s) > 1 else "."))
    b += 1
    R = KQ[S]
    if isinstance(khoi_tao, int):
        o.y(f"Bước {b}. Tính các giá trị đầu bằng công thức {TEN_RK[khoi_tao]}")
        o(f"  Với u = ({', '.join(B.an)}), F = ({', '.join(B.ten_f)}):" if B.m > 1 else
          f"  Với u = {B.an[0]}, F = f:")
        for d in CT_RK[khoi_tao]:
            o("      " + (d if t == "t" else d.replace("tₙ", t + "ₙ")))
        o()
        hang = []
        for n in range(1, S):
            for i, a in enumerate(B.an):
                hang.append([n - 1 if i == 0 else "", chinh_xac(B.t[n - 1]) if i == 0 else "", a,
                             so(R["U"][n - 1][i])] + [so(k[i]) for k in R["KK"][n]] + [so(R["U"][n][i])])
        o(bang(["n", f"{t}ₙ", "ẩn", "uₙ"] + [f"K{cs(j + 1)}" for j in range(khoi_tao)] + ["uₙ₊₁"], hang,
               cot_dau=3))
    else:
        o.y(f"Bước {b}. Các giá trị đầu cho sẵn")
    o()
    o("  Các giá trị đầu và vế phải tương ứng:")
    o()
    f_in = [i for i in range(B.m) if B.loai == 1 or i == B.m - 1]
    o(bang(["n", f"{t}ₙ"] + [f"{a}ₙ" for a in B.an] + [f"{B.ten_f[i]}ₙ" for i in f_in],
           [[n, chinh_xac(B.t[n])] + [so(v) for v in R["U"][n]] + [so(R["F"][n][i]) for i in f_in]
            for n in range(S)], cot_dau=2))
    b += 1

    # --- từng công thức
    for s in ds_s:
        R = KQ[s]
        o.y(f"Bước {b}. Tính theo công thức {ten_cap(s)}, n = {s}, ..., {B.N}")
        b += 1
        in_cong_thuc_he(o, B, s)
        o("  " + (f"Mỗi bước hiệu chỉnh {K} lần." if eps is None else
                  f"Hiệu chỉnh lặp đến khi sai khác giữa hai lần liên tiếp < ε = {eps_chu(eps)}."))
        o()
        in_mot_buoc(o, B, R, s, K, eps)
        o()
        o("  Các bước còn lại tính tương tự:")
        o()
        in_bang_buoc(o, B, R, hang_in, eps)
        if len(hang_in) <= B.N:
            o(f"  (Tính đủ {B.N} bước, bảng chỉ ghi một số bước.)")

    # --- đánh giá
    o.y(f"Bước {b}. Đánh giá sai số")
    canh_bao = in_danh_gia(o, B, ds_s, KQ, chinh, TC, khoi_tao)

    o.muc("KẾT LUẬN")
    for i, a in enumerate(B.an):
        o()
        o(f"  Nghiệm số {a}({t}):")
        o()
        td = ["n", f"{t}ₙ"] + [ten_cap(s) for s in ds_s]
        co = chinh is not None and i < len(chinh[0])
        if co:
            td.append("nghiệm đúng")
        o(bang(td, [[n, chinh_xac(B.t[n])] + [so(KQ[s]["U"][n][i]) for s in ds_s]
                    + ([so(chinh[n][i])] if co else []) for n in hang_in], cot_dau=2))
    o()
    o(f"  Tại {t} = {chinh_xac(B.t[-1])}:")
    for s in ds_s:
        o(f"    {ten_cap(s)}:  " + ",   ".join(f"{a}({chinh_xac(B.t[-1])}) ≈ {so(v)}"
                                              for a, v in zip(B.an, KQ[s]["U"][-1])))
    for d in canh_bao:
        o()
        o("  " + d)
    o()
    o("  (Máy tính giữ đủ chữ số khi tính, chỉ làm tròn khi viết ra.)")
    return KQ


def in_danh_gia(o, B, ds_s, KQ, chinh, TC, khoi_tao):
    cb = []
    goc = chinh if chinh is not None else TC
    if goc is None:
        o("  Không lập được nghiệm đối chiếu (vế phải không xác định tại một số điểm).")
        return cb
    m = len(goc[0])
    if chinh is not None:
        o("  So với nghiệm đúng: " + ",  ".join(f"{a}({B.tb}) = {b.chu}" for a, b in zip(B.an, B.dung)))
    else:
        o(f"  Đề không cho nghiệm đúng nên so với nghiệm tính bằng RK4 với bước nhỏ h/20 = {chinh_xac(B.h / 20)}.")
    o()
    hang = []
    for s in ds_s:
        e = [max(abs(KQ[s]["U"][n][i] - goc[n][i]) for n in range(B.N + 1)) for i in range(m)]
        hang.append([ten_cap(s)] + [mu10(v) for v in e])
        lon = [max(abs(goc[n][i]) for n in range(B.N + 1)) for i in range(m)]
        if any(v > 0.05 * max(l, 1e-300) and v > 1e-6 for v, l in zip(e, lon)):
            cb.append(f"Lưu ý: {ten_cap(s)} sai lệch lớn với h = {chinh_xac(B.h)} (bước quá lớn so với bài toán "
                      "này). Cần giảm h.")
    o(bang(["công thức"] + [f"max|sai số {a}|" for a in B.an[:m]], hang))
    for s, s2 in zip(ds_s, ds_s[1:]):
        e1, e2 = (max(max(abs(KQ[v]["U"][n][i] - goc[n][i]) for n in range(B.N + 1)) for i in range(m))
                  for v in (s, s2))
        if isinstance(khoi_tao, int) and e2 > e1 and s2 + 1 > khoi_tao and not cb:
            o(f"  Nhận xét: {ten_cap(s2)} có cấp cao hơn nhưng sai số không nhỏ hơn {ten_cap(s)}, vì các giá trị đầu")
            o(f"  tính bằng {TEN_RK[khoi_tao]} (cấp {khoi_tao}) đã có sai số lớn hơn sai số của công thức.")
    for d in cb:
        o("  " + d)
    return cb


def mu10(v):
    v = float(v)
    if v < 1e-15:
        return "0" if v == 0 else "< 10⁻¹⁵"
    if v >= 0.1:
        return f"{v:.4g}"
    a, e = f"{v:.2e}".split("e")
    return a + "·10" + mu(int(e))


def eps_chu(v):
    a, e = f"{float(v):.2e}".split("e")
    a = a.rstrip("0").rstrip(".")
    return ("" if a == "1" else a + "·") + "10" + mu(int(e))


def ghi_csv(B, ds_s, KQ, ten):
    f = os.path.join(THU_MUC, re.sub(r'[\\/:*?"<>|]+', "", ten).strip().replace(" ", "_") + "_bang_day_du.csv")
    with open(f, "w", encoding="utf-8-sig", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["n", B.tb] + [f"{a} ({ten_cap(s)})" for s in ds_s for a in B.an])
        for n in range(B.N + 1):
            w.writerow([n, float(B.t[n])] + [repr(v) for s in ds_s for v in KQ[s]["U"][n]])
    return f


# ======================================================================
# PHẦN 7. NHẬP DỮ LIỆU VÀ MENU
# ======================================================================


class Thoat(Exception):
    pass


def thanh_so(s):
    s = str(s).strip().replace("−", "-").replace("–", "-")
    if "," in s and "." not in s:
        s = s.replace(",", ".")
    return Fraction(s)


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


def hang_so(s):
    """Đọc một số hoặc biểu thức hằng như 1/3, pi/2, e^(-1), sqrt(2)."""
    try:
        return thanh_so(s)
    except (ValueError, ZeroDivisionError):
        v = BieuThuc(s, [])
        return Fraction(repr(v()))


def nhap_ham(cau, bien, doc_lap):
    b = hoi(cau, None, lambda s: BieuThuc(s.split("=")[-1], bien, doc_lap))
    print(f"        → hiểu là: {b.chu}")
    return b


def nhap_ten(cau, mac_dinh, so_luong, cam):
    def doi(s):
        t = s.replace(",", " ").split()
        if len(t) != so_luong:
            raise ValueError(f"cần {so_luong} tên")
        if len(set(t)) != len(t) or any(not re.fullmatch(r"[A-Za-z]\d?", v) or v in cam for v in t):
            raise ValueError("mỗi tên là một chữ cái khác nhau, không dùng e")
        return t
    return hoi(cau, mac_dinh, doi)


def nhap_luoi(tb):
    while True:
        t0 = hoi(f"   {tb}₀ (điểm đầu; Enter = 0): ", Fraction(0), hang_so)
        T = hoi("   Điểm cuối: ", None, hang_so)
        if T > t0:
            break
        print("   >> Điểm cuối phải lớn hơn điểm đầu. Nhập lại.")

    def doi(s):
        if re.match(r"\s*[Nn]\s*=", s):
            N = int(s.split("=")[1])
            if N < 2:
                raise ValueError("N ≥ 2")
            return (T - t0) / N, N
        h = hang_so(s.split("=")[-1])
        if h <= 0:
            raise ValueError("h phải dương")
        N = round((T - t0) / h)
        if N < 2 or abs(N * h - (T - t0)) > h / 10 ** 6:
            k = max(2, math.ceil((T - t0) / h))
            raise ValueError(f"đoạn dài {chinh_xac(T - t0)} không chia hết cho h; thử nhập N={k}")
        return (T - t0) / N, N
    while True:
        h, N = hoi("   Bước h (vd: 0.1; hoặc số đoạn, vd: N=10): ", None, doi)
        if N <= 20000:
            return t0, T, h, N
        print("   >> Quá nhiều bước (trên 20000). Nhập h lớn hơn.")


def bai_giai(loai):
    ten = hoi("\n   Tên bài (vd: Câu 39 bài 1; Enter = Bài làm): ", "Bài làm")
    tb = nhap_ten("   Biến độc lập là chữ gì? (Enter = t): ", ["t"], 1, {"e"})[0]
    if loai == 1:
        def doi_m(s):
            v = int(s)
            if not 1 <= v <= 6:
                raise ValueError("từ 1 đến 6")
            return v
        m = hoi("   Hệ có mấy phương trình? (1, 2 hoặc 3; Enter = 1): ", 1, doi_m)
        goi_y = (["y"] if m == 1 else ["x", "y", "z", "u", "v", "w"][:m]) if tb != "x" else \
            ["y", "z", "u", "v", "w", "p"][:m]
        an = nhap_ten(f"   Tên các hàm cần tìm (Enter = {' '.join(goi_y)}): ", goi_y, m, {"e", tb})
        print("\n   Nhập vế phải, viết như trong đề. Ví dụ: 2" + tb + an[0] + f",  {an[0]}(1 - {an[-1]}),  "
              f"e^(-{tb}) + sin({tb}),  sqrt({an[0]})")
        bien = [tb] + an
        bt = [nhap_ham(f"     {a}' = ", bien, tb) for a in an]
    else:
        def doi_c(s):
            v = int(s)
            if not 2 <= v <= 6:
                raise ValueError("từ 2 đến 6 (cấp 1 thì dùng mục 1)")
            return v
        m = hoi("   Phương trình cấp mấy? (2 hoặc 3; Enter = 2): ", 2, doi_c)
        y = nhap_ten("   Tên hàm cần tìm (Enter = y): ", ["y"], 1, {"e", tb})[0]
        an = [y + "'" * i for i in range(m)]
        print(f"\n   Chuyển vế để đạo hàm cấp cao nhất đứng riêng: {y}{chr(39) * m} = f({', '.join([tb] + an)}).")
        print(f"   Ví dụ: 2{y}'' + 30{y}' + {y}/0.016 = 50cos(10t)  thì nhập:  (50cos(10t) - 30{y}' - {y}/0.016)/2"
              if m == 2 else f"   Ví dụ: {y}''' - {y}'' + {tb}{y} = 0  thì nhập:  {y}'' - {tb}{y}")
        bien = [tb] + an
        bt = [nhap_ham(f"     {y}{chr(39) * m} = ", bien, tb)]
    print()
    t0, T, h, N = nhap_luoi(tb)
    u0 = [hoi(f"   {a}({chinh_xac(t0)}) = ", None, hang_so) for a in an]
    B = BaiToan(loai, tb, an, bt, t0, T, h, N, u0)
    try:
        B.F(float(t0), [float(v) for v in u0])
    except ValueError as e:
        print(f"   >> Không giải được: {e}.")
        return

    def doi_s(v):
        r = sorted({int(a) for a in v.replace(",", " ").split()})
        if not r or any(not 2 <= a <= 5 for a in r):
            raise ValueError("s là 2, 3, 4 hoặc 5")
        if max(r) > N:
            raise ValueError(f"chỉ có N = {N} bước nên s không quá {min(N, 5)}")
        return r
    md = [s for s in (2, 3, 4, 5) if s <= N]
    print("\n   Công thức ABs-AMs:  s = 2, 3, 4, 5")
    ds_s = hoi(f"   Chọn s (một hoặc nhiều, vd: 4; Enter = {' '.join(map(str, md))}): ", md, doi_s)
    S = max(ds_s)
    print("\n   Các giá trị đầu tính bằng:  1. RK4    2. RK3    3. RK2    4. Nhập sẵn")
    c = chon("   Chọn (Enter = 1): ", ["1", "2", "3", "4"], "1")
    khoi_tao = {"1": 4, "2": 3, "3": 2, "4": None}[c]
    if khoi_tao is None:
        khoi_tao = []
        for n in range(1, S):
            khoi_tao.append([float(hoi(f"     {a}({chinh_xac(B.t[n])}) = ", None, hang_so)) for a in an])
    print("\n   Hiệu chỉnh: gõ số lần hiệu chỉnh mỗi bước (vd: 1), hoặc sai số ε để lặp (vd: 1e-6)")

    def doi_k(v):
        a = Fraction(v.replace(",", "."))
        if a >= 1:
            if a.denominator != 1 or a > 20:
                raise ValueError("số lần hiệu chỉnh là số nguyên từ 1 đến 20")
            return int(a), None
        if a <= 0:
            raise ValueError("ε phải dương")
        return 1, float(max(a, Fraction(1, 10 ** 13)))
    K, eps = hoi("   Chọn (Enter = 1 lần): ", (1, None), doi_k)

    def doi_dung(v):
        d = [BieuThuc(a.split("=")[-1], [tb]) for a in re.split(r";", v) if a.strip()]
        if len(d) != (m if loai == 1 else 1):
            raise ValueError(f"cần {m if loai == 1 else 1} hàm, cách nhau bởi dấu ;")
        for a in d:
            a(float(t0))
        return d
    B.dung = hoi("   Nghiệm đúng nếu đề có, để tính sai số (Enter = không có): ", "", doi_dung) or None
    global SO_LE

    def doi_le(v):
        a = int(v)
        if not 3 <= a <= 14:
            raise ValueError("từ 3 đến 14")
        return a
    SO_LE = hoi("   Số chữ số sau dấu phẩy khi in (Enter = 7): ", 7, doi_le)
    cach = 1
    if N > 40:
        g = max(1, math.ceil(N / 25))

        def doi_cach(v):
            a = int(v)
            if a < 1:
                raise ValueError("số nguyên dương")
            return a
        cach = hoi(f"   Có {N} bước. Bảng ghi cách mấy bước một? (Enter = {g}; 1 = ghi hết): ", g, doi_cach)
    ct = co_khong("   Viết cả phần xây dựng công thức ABs, AMs?")
    tt = co_khong("   Viết cả thuật toán vào bài?")
    o = BaiLam()
    print("\n")
    try:
        KQ = giai(o, ten, B, ds_s, khoi_tao, K, eps, ct, tt, cach)
    except ValueError as e:
        print(f"\n   >> Không tính tiếp được: {e}.")
        print("      Có thể nghiệm tăng ra vô hạn hoặc bước h quá lớn. Thử giảm h hoặc thu ngắn đoạn.")
        return
    print("\n>>> Đã lưu lời giải vào:", o.luu(ten))
    if cach > 1:
        print(">>> Bảng đủ tất cả các bước:", ghi_csv(B, ds_s, KQ, ten))


def bai_ly_thuyet():
    ds = ["Xây dựng công thức ABs, AMs và công thức dự báo - hiệu chỉnh ABs-AMs, s = 2, 3, 4, 5",
          "Thuật toán giải bài toán 1 (hệ phương trình cấp 1, từ 1 đến 3 chiều)",
          "Thuật toán giải bài toán 2 (phương trình cấp cao, đến cấp 3)"]
    print()
    for i, t in enumerate(ds, 1):
        print(f"     {i}. {t}")

    def doi(s):
        r = sorted({int(v) for v in s.replace(",", " ").split()})
        if any(not 1 <= v <= 3 for v in r):
            raise ValueError("từ 1 đến 3")
        return r
    r = hoi("   Chọn (vd: 1 2 3 cho Câu 38; Enter = tất cả): ", [1, 2, 3], doi)
    ten = hoi("   Tên bài (vd: Câu 38; Enter = Lý thuyết Adams): ", "Lý thuyết Adams")
    o = BaiLam()
    print("\n")
    o("═" * 78)
    o(ten.upper() + ": CÔNG THỨC DỰ BÁO - HIỆU CHỈNH ABs-AMs")
    o("═" * 78)
    if 1 in r:
        o.muc("XÂY DỰNG CÔNG THỨC, s = 2, 3, 4, 5")
        o()
        o("  Xét bài toán Cauchy  y' = f(x, y),  x ∈ [x₀, X],  y(x₀) = y₀.")
        in_xay_dung(o, [2, 3, 4, 5], "x")
    for i in (2, 3):
        if i in r:
            o.muc(f"THUẬT TOÁN GIẢI BÀI TOÁN {i - 1}")
            in_thuat_toan(o, i - 1, [2, 3, 4, 5])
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
            print("  ADAMS: DỰ BÁO - HIỆU CHỈNH ABs-AMs, s = 2, 3, 4, 5")
            print("=" * 60)
            print("  1. Giải bài toán 1: hệ phương trình cấp 1 (1 đến 3 ẩn)")
            print("  2. Giải bài toán 2: phương trình cấp 2, cấp 3")
            print("  3. Xây dựng công thức, viết thuật toán (Câu 38)")
            print("  0. Thoát")
            c = chon("  Chọn (Enter = 1): ", ["0", "1", "2", "3"], "1")
            if c == "0":
                break
            if c == "3":
                bai_ly_thuyet()
            else:
                bai_giai(int(c))
    except (Thoat, KeyboardInterrupt):
        print("\nĐã thoát.")


if __name__ == "__main__":
    main()
