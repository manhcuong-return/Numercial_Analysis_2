# -*- coding: utf-8 -*-
"""
GIẢI ODE BẰNG RUNGE-KUTTA (CHẠY HỎI - ĐÁP)

Chạy:  python giai_rk.py
Chương trình sẽ hỏi lần lượt:
  1. Số nấc s (1-4) và các alpha  -> tự xây dựng công thức RK, in bài giải
  2. Miền ổn định tuyệt đối        -> in bài giải, bảng điểm biên và hình vẽ
  3. Dạng bài, hàm số, giá trị đầu, h, số chữ số thập phân -> chạy và in kết quả

Cách gõ hàm số (cú pháp Python):
  nhân: *    lũy thừa: ** hoặc ^    hàm: sin cos tan exp log sqrt atan sinh cosh ...
  hằng số: pi, e
  ví dụ:  t*y^3*sin(t+y)      (t+y)*cos(1+y')      0.5*x*(1-x) - 0.15*x*y
  đạo hàm có thể gõ y' y'' y''' (hoặc y1 y2 y3)

Hình miền ổn định cần matplotlib (pip install matplotlib); không có vẫn chạy bình thường.
"""
import math
import sys
from fractions import Fraction as Fr

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

GACH = "=" * 72


# =====================================================================
# 1. TIỆN ÍCH NHẬP LIỆU
# =====================================================================

def hoi(cau_hoi, mac_dinh=None):
    goi_y = f" [Enter = {mac_dinh}]" if mac_dinh is not None else ""
    s = input(f"{cau_hoi}{goi_y}: ").strip()
    if s == "" and mac_dinh is not None:
        return str(mac_dinh)
    return s


def hoi_so_nguyen(cau_hoi, mac_dinh=None, nho_nhat=None, lon_nhat=None):
    while True:
        s = hoi(cau_hoi, mac_dinh)
        try:
            v = int(s)
            if (nho_nhat is not None and v < nho_nhat) or (lon_nhat is not None and v > lon_nhat):
                raise ValueError
            return v
        except ValueError:
            print(f"  -> Cần nhập số nguyên trong khoảng [{nho_nhat}, {lon_nhat}].")


def hoi_phan_so(cau_hoi, mac_dinh=None):
    while True:
        s = hoi(cau_hoi, mac_dinh)
        try:
            return Fr(s.replace(",", "."))
        except (ValueError, ZeroDivisionError):
            print("  -> Nhập dạng 1/2, 3/4, 0.5 ...")


def hoi_so_thuc(cau_hoi, mac_dinh=None):
    while True:
        s = hoi(cau_hoi, mac_dinh)
        try:
            return float(eval(chuan_hoa(s), {"__builtins__": {}}, dict(MOI_TRUONG)))
        except Exception:
            print("  -> Nhập một số (có thể dùng pi, 1/3, sqrt(2) ...).")


def hoi_co_khong(cau_hoi, mac_dinh="n"):
    return hoi(cau_hoi + " (y/n)", mac_dinh).lower().startswith("y")


MOI_TRUONG = {k: getattr(math, k) for k in
              ["sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh",
               "exp", "log", "log10", "sqrt", "pi", "e", "floor", "ceil"]}
MOI_TRUONG["abs"] = abs
MOI_TRUONG["ln"] = math.log


def chuan_hoa(bt):
    """Đổi ^ thành **, và y''' y'' y' thành y3 y2 y1."""
    bt = bt.replace("^", "**")
    for n in (5, 4, 3, 2, 1):
        bt = bt.replace("y" + "'" * n, f"y{n}")
    return bt


# =====================================================================
# 2. TIỆN ÍCH PHÂN SỐ, ĐA THỨC
# =====================================================================

def giai_he(A, b):
    """Giải Ax = b bằng phân số. Trả None nếu suy biến."""
    n = len(A)
    M = [[Fr(x) for x in row] + [Fr(b[i])] for i, row in enumerate(A)]
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i] != 0), None)
        if p is None:
            return None
        M[i], M[p] = M[p], M[i]
        M[i] = [x / M[i][i] for x in M[i]]
        for r in range(n):
            if r != i and M[r][i] != 0:
                M[r] = [a - M[r][i] * c for a, c in zip(M[r], M[i])]
    return [M[i][n] for i in range(n)]


def ps(x):
    return str(Fr(x))


def ch(c):
    """Viết c*h gọn: 1/2 -> h/2, 3/4 -> 3h/4, 1 -> h."""
    c = Fr(c)
    if c == 1:
        return "h"
    if c.denominator == 1:
        return f"{c.numerator}h"
    if c.numerator == 1:
        return f"h/{c.denominator}"
    return f"{c.numerator}h/{c.denominator}"


def p_cong(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def p_nhan(a, b):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def p_gtri(a, x):
    return sum(float(c) * x ** i for i, c in enumerate(a))


def p_chuoi(a, bien="z", giam_dan=False):
    so_hang = [(i, Fr(c)) for i, c in enumerate(a) if c != 0]
    if giam_dan:
        so_hang.reverse()
    if not so_hang:
        return "0"
    out = ""
    for idx, (i, c) in enumerate(so_hang):
        dau = "-" if c < 0 else "+"
        c = abs(c)
        if i == 0:
            phan = ps(c)
        else:
            bien_mu = bien if i == 1 else f"{bien}^{i}"
            phan = bien_mu if c == 1 else f"{ps(c)}·{bien_mu}"
        if idx == 0:
            out += ("-" if dau == "-" else "") + phan
        else:
            out += f" {dau} {phan}"
    return out


def ve_so_nguyen(a):
    """Nhân đa thức với BCNN mẫu số để được hệ số nguyên."""
    L = 1
    for c in a:
        L = L * Fr(c).denominator // math.gcd(L, Fr(c).denominator)
    b = [Fr(c) * L for c in a]
    g = 0
    for c in b:
        g = math.gcd(g, int(c))
    if g > 1:
        b = [c / g for c in b]
    if b and b[-1] < 0:
        b = [-c for c in b]
    return b


# =====================================================================
# 3. XÂY DỰNG CÔNG THỨC RK VÀ IN BÀI GIẢI
# =====================================================================

class LoiXayDung(Exception):
    pass


def khai_trien_taylor(s):
    """In phần giải thích hệ điều kiện từ đâu mà có."""
    print("Bước 1. Khai triển Taylor NGHIỆM ĐÚNG tại t_n (f và các đạo hàm tính tại (t_n, y_n)):")
    if s == 1:
        print("   y(t_n+1) = y_n + h·f + O(h^2)          vì y' = f")
        print("Bước 2. Công thức cần tìm:  y_n+1 = y_n + h·r1·f")
        print("Bước 3. Đồng nhất hệ số của h·f ở hai vế:")
        return
    if s == 2:
        print("   y' = f,   y'' = f_t + f·f_y")
        print("   y(t_n+1) = y_n + h·f + h^2/2·(f_t + f·f_y) + O(h^3)")
        print("Bước 2. Khai triển Taylor k2:")
        print("   k1 = f")
        print("   k2 = f + h·(α2·f_t + β21·f·f_y) + O(h^2)")
        print("   y_n+1 = y_n + h·(r1 + r2)·f + h^2·(r2·α2·f_t + r2·β21·f·f_y) + O(h^3)")
        print("Bước 3. Đồng nhất hệ số:   h·f -> (1);   h^2·f_t -> (2);   h^2·f·f_y -> (3)")
        return
    print("   Đặt  F = f_t + f·f_y,    G = f_tt + 2f·f_ty + f^2·f_yy")
    print("   y' = f,   y'' = F,   y''' = G + f_y·F")
    if s == 3:
        print("   y(t_n+1) = y_n + h·f + h^2/2·F + h^3/6·(G + f_y·F) + O(h^4)")
        print("Bước 2. Khai triển Taylor các k_i (dùng β21 = α2, β31 + β32 = α3):")
        print("   k1 = f")
        print("   k2 = f + α2·h·F + h^2/2·α2^2·G + O(h^3)")
        print("   k3 = f + α3·h·F + h^2·(α3^2/2·G + β32·α2·f_y·F) + O(h^3)")
        print("   Thay vào y_n+1 = y_n + h·(r1·k1 + r2·k2 + r3·k3):")
        print("   y_n+1 = y_n + h·(r1 + r2 + r3)·f + h^2·(r2·α2 + r3·α3)·F")
        print("           + h^3·[(r2·α2^2 + r3·α3^2)/2·G + r3·β32·α2·f_y·F] + O(h^4)")
        print("Bước 3. Đồng nhất hệ số:   h·f -> (1);   h^2·F -> (2);   h^3·G -> (3);   h^3·f_y·F -> (4)")
    else:
        print("   y(t_n+1) = y_n + h·y' + h^2/2·y'' + h^3/6·y''' + h^4/24·y'''' + O(h^5)")
        print("Bước 2. Khai triển Taylor k1, k2, k3, k4 đến h^3 rồi thay vào y_n+1.")
        print("Bước 3. Đồng nhất hệ số của từng loại số hạng (dùng α_i = Σ β_ij):")
        print("   h: 1 loại -> (1);      h^2: 1 loại -> (2);")
        print("   h^3: 2 loại -> (3), (5);      h^4: 4 loại -> (4), (6), (7), (8)")


def thu_lai(c, A, b):
    """Thay các hệ số vừa tìm vào điều kiện bậc để kiểm tra."""
    s = len(b)
    Ac = [sum((A[i][j] * c[j] for j in range(i)), Fr(0)) for i in range(s)]       # Σ β_ij α_j
    dk = [("Σ r_i", sum(b), Fr(1))]
    if s >= 2:
        dk.append(("Σ r_i·α_i", sum(b[i] * c[i] for i in range(s)), Fr(1, 2)))
    if s >= 3:
        dk.append(("Σ r_i·α_i^2", sum(b[i] * c[i] ** 2 for i in range(s)), Fr(1, 3)))
        dk.append(("Σ r_i·β_ij·α_j", sum(b[i] * Ac[i] for i in range(s)), Fr(1, 6)))
    if s >= 4:
        dk.append(("Σ r_i·α_i^3", sum(b[i] * c[i] ** 3 for i in range(s)), Fr(1, 4)))
        dk.append(("Σ r_i·α_i·β_ij·α_j", sum(b[i] * c[i] * Ac[i] for i in range(s)), Fr(1, 8)))
        dk.append(("Σ r_i·β_ij·α_j^2",
                   sum(b[i] * A[i][j] * c[j] ** 2 for i in range(s) for j in range(i)), Fr(1, 12)))
        dk.append(("Σ r_i·β_ij·β_jk·α_k",
                   sum(b[i] * A[i][j] * Ac[j] for i in range(s) for j in range(i)), Fr(1, 24)))
    print()
    print("Thử lại (thay các hệ số vào điều kiện bậc):")
    for ten, gt, can in dk:
        print(f"   {ten} = {ps(gt)}   (cần {ps(can)})  ->  {'đúng' if gt == can else 'SAI'}")
    if all(gt == can for _, gt, can in dk):
        print(f"   => Công thức đạt bậc {s}: sai số địa phương O(h^{s + 1}), sai số toàn cục O({'h' if s == 1 else f'h^{s}'}).")


def xay_dung(s, al):
    """al = [alpha2, ..., alpha_s]. Trả về (c, A, b) và in các bước giải."""
    c = [Fr(0)] + list(al)
    print()
    print(GACH)
    print(f"PHẦN 1. XÂY DỰNG CÔNG THỨC RK{s}"
          + (" (" + ", ".join(f"α{i + 2} = {ps(a)}" for i, a in enumerate(al)) + ")" if al else ""))
    print(GACH)
    print("Dạng tổng quát:")
    for i in range(s):
        if i == 0:
            print("   k1 = f(t_n, y_n)")
        else:
            tong = " + ".join(f"β{i + 1}{j + 1}·k{j + 1}" for j in range(i))
            print(f"   k{i + 1} = f(t_n + α{i + 1}·h, y_n + h·({tong}))")
    print("   y_n+1 = y_n + h·(" + " + ".join(f"r{i + 1}·k{i + 1}" for i in range(s)) + ")")
    if s >= 2:
        print("Với điều kiện: α_i = tổng các β_ij (đi bao nhiêu theo t thì ước lượng y bấy nhiêu).")
    print(f"Yêu cầu: khai triển Taylor khớp với nghiệm đúng đến h^{s} (cấp {s}).")
    print()

    khai_trien_taylor(s)
    if s == 1:
        print("Điều kiện cấp 1:  r1 = 1   ->  phương pháp Euler.")
        return [Fr(0)], [[]], [Fr(1)]

    if s == 2:
        a2 = c[1]
        if a2 == 0:
            raise LoiXayDung("α2 phải khác 0.")
        print("Hệ điều kiện cấp 2:")
        print("   (1) r1 + r2 = 1")
        print("   (2) r2·α2 = 1/2")
        print("   (3) r2·β21 = 1/2      (=> β21 = α2)")
        r2 = 1 / (2 * a2)
        r1 = 1 - r2
        print(f"Thay α2 = {ps(a2)}:")
        print(f"   (2): r2 = 1/(2·{ps(a2)}) = {ps(r2)}")
        print(f"   (1): r1 = 1 - {ps(r2)} = {ps(r1)}")
        print(f"   β21 = α2 = {ps(a2)}")
        return c, [[], [a2]], [r1, r2]

    if s == 3:
        a2, a3 = c[1], c[2]
        print("Hệ điều kiện cấp 3:")
        print("   (1) r1 + r2 + r3 = 1")
        print("   (2) r2·α2 + r3·α3 = 1/2")
        print("   (3) r2·α2^2 + r3·α3^2 = 1/3")
        print("   (4) r3·β32·α2 = 1/6")
        print(f"Thay α2 = {ps(a2)}, α3 = {ps(a3)}:")
        print(f"   (2): {ps(a2)}·r2 + {ps(a3)}·r3 = 1/2")
        print(f"   (3): {ps(a2 ** 2)}·r2 + {ps(a3 ** 2)}·r3 = 1/3")
        nghiem = giai_he([[a2, a3], [a2 ** 2, a3 ** 2]], [Fr(1, 2), Fr(1, 3)])
        if nghiem is None:
            raise LoiXayDung("Hệ (2),(3) suy biến: chương trình cần α2, α3 khác 0 và khác nhau.")
        r2, r3 = nghiem
        print("   Giải hệ (2),(3):")
        print(f"      Từ (2):  r2 = (1/2 - {ps(a3)}·r3)/({ps(a2)}) = {p_chuoi([1 / (2 * a2), -a3 / a2], 'r3')}")
        print(f"      Thế vào (3):  {ps(a2 ** 2)}·({p_chuoi([1 / (2 * a2), -a3 / a2], 'r3')}) + {ps(a3 ** 2)}·r3 = 1/3")
        print(f"      <=>  {ps(a3 ** 2 - a2 * a3)}·r3 = {ps(Fr(1, 3) - a2 / 2)}   =>   r3 = {ps(r3)}")
        print(f"      =>  r2 = {ps(1 / (2 * a2))} - ({ps(a3 / a2)})·({ps(r3)}) = {ps(r2)}")
        r1 = 1 - r2 - r3
        print(f"   (1): r1 = 1 - {ps(r2)} - {ps(r3)} = {ps(r1)}")
        if r3 == 0:
            raise LoiXayDung("r3 = 0 nên (4) vô nghiệm: không tồn tại RK3 với bộ α này.")
        b32 = 1 / (6 * r3 * a2)
        b31 = a3 - b32
        print(f"   (4): β32 = 1/(6·r3·α2) = 1/(6·{ps(r3)}·{ps(a2)}) = {ps(b32)}")
        print(f"   β31 = α3 - β32 = {ps(a3)} - {ps(b32)} = {ps(b31)};   β21 = α2 = {ps(a2)}")
        return c, [[], [a2], [b31, b32]], [r1, r2, r3]

    # s == 4
    a2, a3, a4 = c[1], c[2], c[3]
    print("Hệ điều kiện cấp 4 (8 phương trình):")
    print("   (1) Σ r_i = 1            (2) Σ r_i·α_i = 1/2")
    print("   (3) Σ r_i·α_i^2 = 1/3    (4) Σ r_i·α_i^3 = 1/4")
    print("   (5) Σ r_i·β_ij·α_j = 1/6         (6) Σ r_i·α_i·β_ij·α_j = 1/8")
    print("   (7) Σ r_i·β_ij·α_j^2 = 1/12      (8) r4·β43·β32·α2 = 1/24")
    if a4 != 1:
        raise LoiXayDung("Định lý Butcher: RK 4 nấc cấp 4 bắt buộc α4 = 1. Không tồn tại công thức.")
    if a2 == a3:
        if a2 != Fr(1, 2):
            raise LoiXayDung("Khi α2 = α3 chỉ có nghiệm với α2 = α3 = 1/2.")
        print("α2 = α3 = 1/2, α4 = 1: hệ có một họ nghiệm; chọn r3 = 1/3 -> RK4 cổ điển:")
        print("   r = (1/6, 1/3, 1/3, 1/6),  β21 = 1/2, β32 = 1/2, β43 = 1, các β khác = 0")
        return ([Fr(0), Fr(1, 2), Fr(1, 2), Fr(1)],
                [[], [Fr(1, 2)], [Fr(0), Fr(1, 2)], [Fr(0), Fr(0), Fr(1)]],
                [Fr(1, 6), Fr(1, 3), Fr(1, 3), Fr(1, 6)])
    print(f"Thay α = (0, {ps(a2)}, {ps(a3)}, 1).")
    print("Bước A: giải (1)-(4) (tuyến tính theo r):")
    for k in range(4):
        print(f"   {' + '.join(f'{ps(ci ** k)}·r{i + 1}' for i, ci in enumerate(c))} = {ps(Fr(1, k + 1))}")
    r = giai_he([[ci ** k for ci in c] for k in range(4)], [Fr(1, k + 1) for k in range(4)])
    if r is None:
        raise LoiXayDung("Hệ (1)-(4) suy biến: cần các α khác nhau và khác 0.")
    print("   => " + ", ".join(f"r{i + 1} = {ps(x)}" for i, x in enumerate(r)))
    _, r2, r3, r4 = r
    print("Bước B: giải (5),(6),(7) theo β32, β42, β43:")
    A3 = [[r3 * a2, r4 * a2, r4 * a3],
          [r3 * a3 * a2, r4 * a4 * a2, r4 * a4 * a3],
          [r3 * a2 ** 2, r4 * a2 ** 2, r4 * a3 ** 2]]
    vp = [Fr(1, 6), Fr(1, 8), Fr(1, 12)]
    for row, v in zip(A3, vp):
        print(f"   {ps(row[0])}·β32 + {ps(row[1])}·β42 + {ps(row[2])}·β43 = {ps(v)}")
    bb = giai_he(A3, vp)
    if bb is None:
        raise LoiXayDung("Hệ (5)-(7) suy biến.")
    b32, b42, b43 = bb
    print(f"   => β32 = {ps(b32)}, β42 = {ps(b42)}, β43 = {ps(b43)}")
    kt = r4 * b43 * b32 * a2
    print(f"Kiểm tra (8): r4·β43·β32·α2 = {ps(kt)}  (cần 1/24)  ->  {'thỏa' if kt == Fr(1, 24) else 'KHÔNG thỏa'}")
    if kt != Fr(1, 24):
        raise LoiXayDung("(8) không thỏa: không tồn tại RK4 với bộ α này.")
    b31 = a3 - b32
    b41 = a4 - b42 - b43
    print(f"   β31 = α3 - β32 = {ps(b31)},  β41 = α4 - β42 - β43 = {ps(b41)},  β21 = {ps(a2)}")
    return c, [[], [a2], [b31, b32], [b41, b42, b43]], r


def in_cong_thuc(c, A, b):
    s = len(b)
    print()
    print("KẾT QUẢ - CÔNG THỨC CẦN TÌM:")
    for i in range(s):
        t_arg = "t_n" if c[i] == 0 else f"t_n + {ch(c[i])}"
        y_arg = "y_n"
        for j in range(i):
            a = Fr(A[i][j])
            if a != 0:
                y_arg += f" {'-' if a < 0 else '+'} {ch(abs(a))}·k{j + 1}"
        print(f"   k{i + 1} = f({t_arg}, {y_arg})")
    L = 1
    for x in b:
        L = L * Fr(x).denominator // math.gcd(L, Fr(x).denominator)
    hs = [Fr(x) * L for x in b]
    tong = ""
    for i, x in enumerate(hs):
        if x == 0:
            continue
        dau = "-" if x < 0 else "+"
        hs_str = "" if abs(x) == 1 else str(abs(x))
        tong += (("-" if dau == "-" else "") if tong == "" else f" {dau} ") + f"{hs_str}k{i + 1}"
    he = "h" if L == 1 else f"h/{L}"
    print(f"   y_n+1 = y_n + {he}·({tong})")
    print()
    print("Bảng Butcher:")
    w = 8
    for i in range(s):
        print(ps(c[i]).rjust(w) + " |" + "".join(ps(A[i][j]).rjust(w) for j in range(i)))
    print(" " * w + "-+" + "-" * (w * s))
    print(" " * w + " |" + "".join(ps(x).rjust(w) for x in b))


# =====================================================================
# 4. MIỀN ỔN ĐỊNH TUYỆT ĐỐI (in như bài giải)
# =====================================================================

def bien_theo_x(R, x, y_max=6.0, buoc=0.01):
    """Các y > 0 mà |R(x + iy)| = 1, kèm |R| < 1 ở ngay phía trên trục thực hay không."""
    def g(y):
        z = complex(x, y)
        return abs(sum(float(a) * z ** i for i, a in enumerate(R))) - 1
    kq, y0, g0 = [], 1e-9, g(1e-9)
    trong = g0 < 0
    y = buoc
    while y <= y_max:
        g1 = g(y)
        if g0 * g1 < 0:
            lo, hi = y0, y
            for _ in range(60):
                m = (lo + hi) / 2
                if g(lo) * g(m) <= 0:
                    hi = m
                else:
                    lo = m
            kq.append((lo + hi) / 2)
        y0, g0, y = y, g1, y + buoc
    return kq, trong


def ve_mien(R, z_bien, y_bien, s):
    """Vẽ miền ổn định, trả về tên file hoặc None nếu máy không có matplotlib."""
    try:
        import numpy as np
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    X, Y = np.meshgrid(np.linspace(-3.5, 1.5, 600), np.linspace(-3.5, 3.5, 800))
    Z = X + 1j * Y
    M = np.abs(sum(float(a) * Z ** i for i, a in enumerate(R)))
    fig, ax = plt.subplots(figsize=(5.6, 6.8))
    ax.contourf(X, Y, M, levels=[0, 1], colors=["#cfe2f7"])
    ax.contour(X, Y, M, levels=[1], colors=["#2a78d6"], linewidths=2)
    ax.axhline(0, color="black", lw=0.8)
    ax.axvline(0, color="black", lw=0.8)
    diem = [(0, 0)]
    if z_bien is not None:
        diem.append((z_bien, 0))
        ax.annotate(f"{z_bien:.4f}", (z_bien, 0), xytext=(-6, 8), textcoords="offset points", ha="right")
    if y_bien is not None:
        diem += [(0, y_bien), (0, -y_bien)]
        for dau in (1, -1):
            ax.annotate(f"{dau * y_bien:.4f}i", (0, dau * y_bien), xytext=(24, -4), textcoords="offset points")
    ax.plot(*zip(*diem), "o", color="#d9541e")
    ax.text(-1.0, 0.3, "|R(z)| < 1", ha="center", fontsize=12)
    ax.set(xlabel="Re(z)", ylabel="Im(z)", title=f"Miền ổn định tuyệt đối của RK{s}, z = hλ")
    ax.set_aspect("equal")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    tep = f"mien_on_dinh_rk{s}.png"
    try:
        fig.savefig(tep, dpi=150)
    except OSError:
        tep = None
    plt.close(fig)
    return tep


def mien_on_dinh(c, A, b):
    s = len(b)
    print()
    print(GACH)
    print("PHẦN 2. MIỀN ỔN ĐỊNH TUYỆT ĐỐI")
    print(GACH)
    print("Ý tưởng: áp dụng công thức cho phương trình thử y' = λy (λ ∈ C, Re λ < 0).")
    print("Nghiệm đúng y = C·e^(λt) -> 0 khi t -> ∞, nên nghiệm số y_n cũng phải -> 0.")
    print()
    print("Bước 1. Tính h·k_i, thay f(t, y) = λy và đặt z = hλ:")
    q = []
    for i in range(s):
        trong = [Fr(1)]
        y_arg = "y_n"
        for j in range(i):
            if A[i][j] != 0:
                trong = p_cong(trong, [Fr(A[i][j]) * x for x in q[j]])
                a = Fr(A[i][j])
                hs = "" if abs(a) == 1 else f"{ps(abs(a))}·"
                y_arg += f" {'-' if a < 0 else '+'} {hs}h·k{j + 1}"
        qi = [Fr(0)] + trong
        q.append(qi)
        if i == 0:
            print("   h·k1 = hλ·y_n = z·y_n")
        else:
            print(f"   h·k{i + 1} = hλ·({y_arg})")
            print(f"        = z·({p_chuoi(trong)})·y_n = ({p_chuoi(qi)})·y_n")
    R = [Fr(1)]
    for i in range(s):
        R = p_cong(R, [Fr(b[i]) * x for x in q[i]])
    print()
    print("Bước 2. Thay vào công thức y_n+1 và gom theo lũy thừa của z:")
    print("   y_n+1 = y_n + " + " + ".join(f"({ps(x)})·h·k{i + 1}" for i, x in enumerate(b) if x != 0))
    for m in range(1, s + 1):
        sh = [f"({ps(b[i])})·({ps(q[i][m])})" for i in range(s) if m < len(q[i]) and q[i][m] != 0 and b[i] != 0]
        print(f"   hệ số của {'z' if m == 1 else f'z^{m}'}:  " + " + ".join(sh) + f" = {ps(R[m])}")
    print(f"=> y_n+1 = R(z)·y_n,  với  R(z) = {p_chuoi(R)}")
    print(f"   (Đây chính là khai triển Taylor của e^z đến z^{s}: mọi RK {s} nấc bậc {s} có cùng R(z).)")
    print()
    print("Bước 3. Điều kiện ổn định:")
    print("   y_n = [R(z)]^n·y_0,  nên  y_n -> 0 với mọi y_0  <=>  |R(z)| < 1")
    print("Miền ổn định tuyệt đối:  S = { z ∈ C :  |" + p_chuoi(R) + "| < 1 }")
    print()
    print("Bước 4. Mô tả miền S: tìm giao với trục thực, trục ảo rồi vẽ biên.")

    # --- trục thực
    print()
    print("a) Trên trục thực: z thực thì  |R(z)| < 1  <=>  -1 < R(z) < 1")
    z_truoc, z = 0.0, -1e-6
    buoc = 1e-4
    z_bien = None
    while z > -50:
        if abs(p_gtri(R, z)) >= 1:
            lo, hi = z, z_truoc
            for _ in range(80):
                m = (lo + hi) / 2
                if abs(p_gtri(R, m)) >= 1:
                    lo = m
                else:
                    hi = m
            z_bien = (lo + hi) / 2
            break
        z_truoc, z = z, z - buoc
    if z_bien is None:
        print("   |R(z)| < 1 với mọi z < 0 đã xét.")
    else:
        zs = f"{z_bien:.6f}"
        if s == 1:
            print("   R(z) = 1 + z đồng biến trên R.")
            print("   * R(z) < 1  <=>  z < 0")
            print("   * R(z) > -1 <=>  z > -2")
        elif s == 2:
            print("   * R(z) = 1/2·[(z + 1)^2 + 1] >= 1/2 > -1 với mọi z thực  (luôn đúng)")
            print("   * R(z) < 1  <=>  z + 1/2·z^2 < 0  <=>  z·(z + 2) < 0  <=>  -2 < z < 0")
        elif s == 3:
            print("   R'(z) = 1 + z + 1/2·z^2 = 1/2·[(z + 1)^2 + 1] > 0 với mọi z  =>  R đồng biến trên R.")
            print("   * R(0) = 1, nên  R(z) < 1  <=>  z < 0")
            print("   * R(z) = -1 <=>  z^3 + 3·z^2 + 6·z + 12 = 0")
            print(f"     R đồng biến nên phương trình có nghiệm thực duy nhất  z* ≈ {zs}")
            print("     Vậy  R(z) > -1  <=>  z > z*")
        else:
            print("   * R(z) > -1 luôn đúng, vì R(z) > 0 với mọi z thực:")
            print("       R bậc 4, hệ số cao nhất dương nên có giá trị nhỏ nhất tại z0 với R'(z0) = 0;")
            print("       mà R(z) = R'(z) + 1/24·z^4  nên  min R = 1/24·z0^4 > 0  (z0 ≠ 0 vì R'(0) = 1)")
            print("   * R(z) < 1  <=>  z + 1/2·z^2 + 1/6·z^3 + 1/24·z^4 < 0")
            print("               <=>  z·g(z) < 0,  với  g(z) = z^3 + 4·z^2 + 12·z + 24")
            print("       g'(z) = 3·z^2 + 8·z + 12 có Δ = 64 - 144 < 0 nên g' > 0, g đồng biến")
            print(f"       => g có nghiệm thực duy nhất  z* ≈ {zs}")
            print("       Với z > 0: z·g(z) > 0 (loại).  Với z < 0: cần g(z) > 0  <=>  z > z*")
        print(f"   => Khoảng ổn định tuyệt đối: ({z_bien:.4f}; 0)")
        print(f"   => Với λ thực âm: cần h < {-z_bien:.4f}/|λ|")

    # --- trục ảo
    print()
    print("b) Trên trục ảo (z = iy):")
    re = [Fr(0)] * len(R)
    im = [Fr(0)] * len(R)
    for k, a in enumerate(R):
        dau = [1, 1, -1, -1][k % 4]
        if k % 2 == 0:
            re[k] = a * dau
        else:
            im[k] = a * dau
    Q = p_cong(p_cong(p_nhan(re, re), p_nhan(im, im)), [-1])
    print("   Dùng i^2 = -1, i^3 = -i, i^4 = 1, tách phần thực và phần ảo:")
    print(f"   R(iy) = ({p_chuoi(re, 'y')}) + i·({p_chuoi(im, 'y')})")
    print(f"   |R(iy)|^2 = ({p_chuoi(re, 'y')})^2 + ({p_chuoi(im, 'y')})^2 = {p_chuoi(p_cong(Q, [1]), 'y')}")
    print(f"   |R(iy)|^2 - 1 = {p_chuoi(Q, 'y')}")
    thap = next(i for i, x in enumerate(Q) if x != 0)
    cao = max(i for i, x in enumerate(Q) if x != 0)
    yy, y_bien = 1e-3, None
    if p_gtri(Q, yy) < 0:
        while yy < 20:
            if p_gtri(Q, yy) >= 0:
                lo, hi = yy - 1e-3, yy
                for _ in range(80):
                    m = (lo + hi) / 2
                    if p_gtri(Q, m) >= 0:
                        hi = m
                    else:
                        lo = m
                y_bien = (lo + hi) / 2
                break
            yy += 1e-3
        dang = ""
        y2 = Fr(y_bien ** 2).limit_denominator(1000)
        if abs(float(y2) - y_bien ** 2) < 1e-9:
            dang = f" = √({ps(y2)})"
        trong_ngoac = p_chuoi([x / Q[cao] for x in Q[thap:cao + 1]], "y", giam_dan=True)
        print(f"                 = {ps(Q[cao])}·y^{thap}·({trong_ngoac})")
        print(f"   |R(iy)| < 1  <=>  y ≠ 0 và {trong_ngoac} < 0")
        print(f"   |R(iy)| < 1  <=>  0 < |y| < {y_bien:.6f}{dang}")
        print("   => Miền ổn định chứa đoạn trục ảo này (tốt cho bài toán dao động).")
    else:
        print("   Biểu thức này > 0 với mọi y ≠ 0  =>  |R(iy)| > 1")
        print("   => Miền ổn định KHÔNG chứa điểm nào của trục ảo (tại y = 0 thì |R| = 1, cũng không thuộc S).")

    # --- biên và hình vẽ
    print()
    print("c) Biên và hình dạng của miền:")
    print("   Biên là đường cong |R(z)| = 1, tức R(z) = e^(iθ), 0 <= θ <= 2π.")
    print("   R có hệ số thực nên đường cong đối xứng qua trục thực; S là phần bên trong đường cong.")
    if s == 1:
        print("   |1 + z| < 1 là hình tròn (không kể biên) tâm -1, bán kính 1.")
    print("   Các điểm trên biên để vẽ (z = x ± iy):")
    print("        x       y")
    print("     " + "-" * 24)
    xs = [k / 4 for k in range(-12, 1)] + [0.02, 0.1, 0.2, 0.3]
    if z_bien is not None:
        print(f"   {z_bien:8.4f}   0")
    for x in xs:
        if z_bien is not None and abs(x - z_bien) < 1e-6:
            continue
        ys, _ = bien_theo_x(R, x)
        if x == 0:
            ys = [0.0] + ([y_bien] if y_bien is not None else [])
        if ys:
            print(f"   {x:8.4f}   " + ";  ".join(f"{v:.4f}" if v else "0" for v in ys))
    tep = ve_mien(R, z_bien, y_bien, s)
    print(f"   Hình vẽ: {tep}" if tep else "   (Chưa vẽ được hình: cần cài  pip install matplotlib)")

    print()
    print("KẾT LUẬN PHẦN 2:")
    print("   S = { z = hλ ∈ C :  |" + p_chuoi(R) + "| < 1 }")
    if z_bien is not None:
        print(f"   Khoảng ổn định thực: ({z_bien:.4f}; 0)  ->  λ thực âm thì chọn h < {-z_bien:.4f}/|λ|")
        print(f"   Ví dụ λ = -100:  h < {-z_bien / 100:.6f}")
    return R


# =====================================================================
# 5. NHẬP BÀI TOÁN
# =====================================================================

def bien_dich(bt, ten_bien):
    bt2 = chuan_hoa(bt)
    code = compile(bt2, "<hàm>", "eval")
    for ten in code.co_names:
        if ten not in MOI_TRUONG and ten not in ten_bien:
            raise NameError(f"tên '{ten}' không hợp lệ (biến cho phép: {', '.join(ten_bien)})")
    return code


def hoi_ham(nhan, ten_bien, thu_gia_tri):
    while True:
        bt = hoi(nhan)
        try:
            code = bien_dich(bt, ten_bien)
            mt = dict(MOI_TRUONG)
            mt.update(thu_gia_tri)
            float(eval(code, {"__builtins__": {}}, mt))
            return code, bt
        except Exception as e:
            print(f"  -> Lỗi biểu thức: {e}. Gõ lại.")


def nhap_bai_toan():
    print()
    print(GACH)
    print("PHẦN 3. NHẬP BÀI TOÁN")
    print(GACH)
    print("Dạng bài:  1) y' = f(t, y)    2) ODE cấp cao y^(m) = f(t, y, y', ...)    3) Hệ ODE")
    loai = hoi_so_nguyen("Chọn dạng", 1, 1, 3)
    t0 = hoi_so_thuc("t0 (thời điểm đầu)", 0)
    T = hoi_so_thuc("T  (thời điểm cuối)", 1)
    h = hoi_so_thuc("h  (bước lưới)", 0.1)

    if loai == 1:
        ten = ["y"]
        y0 = [hoi_so_thuc(f"y({t0:g})")]
        code, bt = hoi_ham("y' = ", ["t", "y"], {"t": t0, "y": y0[0]})

        def F(t, Y):
            return [eval(code, {"__builtins__": {}}, {**MOI_TRUONG, "t": t, "y": Y[0]})]
        mo_ta = [f"y' = {bt}"]
    elif loai == 2:
        m = hoi_so_nguyen("Cấp m của phương trình", 2, 2, 5)
        ten = ["y"] + ["y" + "'" * k for k in range(1, m)]
        bien = ["t", "y"] + [f"y{k}" for k in range(1, m)]
        y0 = [hoi_so_thuc(f"{ten[k]}({t0:g})") for k in range(m)]
        thu = {"t": t0, "y": y0[0], **{f"y{k}": y0[k] for k in range(1, m)}}
        code, bt = hoi_ham("y" + "'" * m + " = ", bien, thu)

        def F(t, Y):
            mt = {**MOI_TRUONG, "t": t, "y": Y[0], **{f"y{k}": Y[k] for k in range(1, m)}}
            return list(Y[1:]) + [eval(code, {"__builtins__": {}}, mt)]
        dau_phay = "'" * m
        mo_ta = [f"y{dau_phay} = {bt}",
                 "Đặt u1 = y, " + ", ".join(f"u{k + 1} = {ten[k]}" for k in range(1, m)) + ", được hệ cấp 1:"]
        for k in range(1, m):
            mo_ta.append(f"   u{k}' = u{k + 1}")
        mo_ta.append(f"   u{m}' = {bt}   (thay y, y', ... bởi u1, u2, ...)")
    else:
        k = hoi_so_nguyen("Số phương trình của hệ", 2, 2, 10)
        mac_dinh = " ".join(["x", "y", "z", "w", "u", "v", "p", "q", "r", "s"][:k])
        while True:
            ten = hoi("Tên các ẩn, cách nhau bởi dấu cách", mac_dinh).split()
            if len(ten) == k and "t" not in ten and all(x.isidentifier() for x in ten):
                break
            print(f"  -> Cần đúng {k} tên, khác 't'.")
        y0 = [hoi_so_thuc(f"{x}({t0:g})") for x in ten]
        thu = {"t": t0, **dict(zip(ten, y0))}
        codes, mo_ta = [], []
        for x in ten:
            code, bt = hoi_ham(f"{x}' = ", ["t"] + ten, thu)
            codes.append(code)
            mo_ta.append(f"{x}' = {bt}")

        def F(t, Y):
            mt = {**MOI_TRUONG, "t": t, **dict(zip(ten, Y))}
            return [eval(cd, {"__builtins__": {}}, mt) for cd in codes]

    so_cs = hoi_so_nguyen("Số chữ số sau dấu phẩy khi in", 6, 0, 15)
    N = int(round((T - t0) / h))
    mac_dinh_in = max(1, N // 10)
    moi_n = hoi_so_nguyen(f"In kết quả mỗi bao nhiêu bước (N = {N})", mac_dinh_in, 1, max(1, N))
    s_t = hoi("In thêm tại các t (cách nhau dấu cách, Enter bỏ qua)", "")
    cac_t = []
    for x in s_t.replace(",", " ").split():
        try:
            cac_t.append(float(x))
        except ValueError:
            pass
    so_buoc_ct = hoi_so_nguyen("In chi tiết k_i cho bao nhiêu bước đầu", 1, 0, 50)
    hien_k = hoi_co_khong("Hiện các cột k1, k2, ... trong bảng kết quả?", "y")
    return dict(hien_k=hien_k, F=F, ten=ten, y0=y0, t0=t0, T=T, h=h, N=N, so_cs=so_cs,
                moi_n=moi_n, cac_t=cac_t, so_buoc_ct=so_buoc_ct, mo_ta=mo_ta, loai=loai)


# =====================================================================
# 6. GIẢI VÀ IN KẾT QUẢ
# =====================================================================

def buoc_rk(F, t, Y, h, c, A, b):
    K = []
    for i in range(len(b)):
        Yi = [Y[m] + h * sum(A[i][j] * K[j][m] for j in range(i)) for m in range(len(Y))]
        K.append([float(v) for v in F(t + c[i] * h, Yi)])
    Ymoi = [Y[m] + h * sum(b[i] * K[i][m] for i in range(len(b))) for m in range(len(Y))]
    return Ymoi, K


def giai(bt, h, N, c, A, b, ghi_chi_tiet=0, in_ra=None):
    cf = [float(x) for x in c]
    Af = [[float(x) for x in row] for row in A]
    bf = [float(x) for x in b]
    ds = [list(bt["y0"])]
    Ks = []
    Y = list(bt["y0"])
    for n in range(N):
        t = bt["t0"] + n * h
        try:
            Y, K = buoc_rk(bt["F"], t, Y, h, cf, Af, bf)
        except (OverflowError, ZeroDivisionError, ValueError):
            Y, K = [float("inf")] * len(Y), []
        if n < ghi_chi_tiet and in_ra and K:
            in_ra(n, t, ds[-1], K, Y)
        ds.append(Y)
        Ks.append(K)
        if not all(math.isfinite(v) and abs(v) < 1e100 for v in Y):
            break
    return ds, Ks


def so(v, cs, rong=0):
    if not math.isfinite(v):
        return f"{'inf':>{rong}}"
    if v != 0 and (abs(v) >= 1e8 or abs(v) < 10 ** (-cs)):
        return f"{v:{rong}.{cs}e}"
    return f"{v:{rong}.{cs}f}"


def chay(c, A, b):
    bt = nhap_bai_toan()
    cs, ten, h, N, t0 = bt["so_cs"], bt["ten"], bt["h"], bt["N"], bt["t0"]
    print()
    print(GACH)
    print("PHẦN 4. KẾT QUẢ")
    print(GACH)
    for dong in bt["mo_ta"]:
        print(dong)
    print(f"t ∈ [{t0:g}, {bt['T']:g}], h = {h:g}, N = {N} bước;  "
          + ", ".join(f"{x}({t0:g}) = {v:g}" for x, v in zip(ten, bt["y0"])))
    if bt["loai"] != 1:
        print("(Với hệ: y_n và các k_i là vectơ, tính theo từng thành phần.)")

    print()
    print("Kí hiệu:  n = số thứ tự bước,  t_n = t0 + n·h,  "
          + ("y_n ≈ y(t_n)" if len(ten) == 1 else "y_n = (" + ", ".join(ten) + ") tại t_n"))
    print("          k_i = giá trị của vế phải f tại nấc thứ i (độ dốc dùng để đi từ t_n đến t_n+1)")
    print("Cách làm: ở mỗi bước tính lần lượt "
          + ", ".join(f"k{i + 1}" for i in range(len(b))) + " rồi tính y_n+1; lặp lại đến t = T.")

    def vec(v):
        return so(v[0], cs) if len(v) == 1 else "(" + ", ".join(so(x, cs) for x in v) + ")"

    def in_chi_tiet(n, t, Yt, K, Y):
        print(f"\nBước {n + 1}: từ t_{n} = {t:g}, y_{n} = {vec(Yt)}  đến  t_{n + 1} = {t + h:g}")
        for i, k in enumerate(K):
            Yi = [Yt[m] + h * sum(float(A[i][j]) * K[j][m] for j in range(i)) for m in range(len(Yt))]
            t_arg = f"t_{n}" + (f" + {ch(c[i])}" if c[i] != 0 else "")
            y_arg = f"y_{n}"
            for j in range(i):
                a = Fr(A[i][j])
                if a != 0:
                    y_arg += f" {'-' if a < 0 else '+'} {ch(abs(a))}·k{j + 1}"
            print(f"   k{i + 1} = f({t_arg}, {y_arg})")
            print(f"      = f({t + float(c[i]) * h:g}, {vec(Yi)}) = {vec(k)}")
        tong = [sum(float(b[i]) * K[i][m] for i in range(len(b))) for m in range(len(Yt))]
        print(f"   y_{n + 1} = y_{n} + h·(" + " + ".join(f"({ps(x)})·k{i + 1}" for i, x in enumerate(b) if x != 0) + ")")
        print(f"      = {vec(Yt)} + {h:g}·{f'({vec(tong)})' if len(ten) == 1 else vec(tong)} = {vec(Y)}")
        if len(ten) > 1:
            print("      tức là " + ", ".join(f"{x} = {so(v, cs)}" for x, v in zip(ten, Y)))

    ds, Ks = giai(bt, h, N, c, A, b, bt["so_buoc_ct"], in_chi_tiet)
    xong = len(ds) - 1
    if xong < N:
        print(f"\n!! Nghiệm bùng nổ tại bước {xong} (t = {t0 + xong * h:g}): "
              "h quá lớn (không ổn định) hoặc nghiệm thật sự tiến ra vô cùng.")

    chi_so = set(range(0, xong + 1, bt["moi_n"])) | {xong}
    for tt in bt["cac_t"]:
        n = int(round((tt - t0) / h))
        if 0 <= n <= xong:
            chi_so.add(n)
    s_nac = len(b)
    if len(ten) == 1:
        ten_k = [f"k{i + 1}" for i in range(s_nac)]
    else:
        ten_k = [f"k{i + 1}({x})" for i in range(s_nac) for x in ten]
    rong = max(cs + 10, max(len(x) for x in ten_k) + 2)
    if bt["hien_k"]:
        print("\n(Hàng n: các k_i tính từ y_n để ra y_n+1; hàng cuối không có k)")
    tieu_de = "n".rjust(7) + "t".rjust(rong) + "".join(x.rjust(rong) for x in ten)
    if bt["hien_k"]:
        tieu_de += "".join(x.rjust(rong) for x in ten_k)
    print()
    print(tieu_de)
    for n in sorted(chi_so):
        dong = f"{n:7d}" + so(t0 + n * h, cs, rong) + "".join(so(v, cs, rong) for v in ds[n])
        if bt["hien_k"]:
            if n < len(Ks) and Ks[n]:
                dong += "".join(so(Ks[n][i][m], cs, rong) for i in range(s_nac) for m in range(len(ten)))
            else:
                dong += "".join("".rjust(rong) for _ in ten_k)
        print(dong)
    print()
    if xong < N:
        print(f"KHÔNG có đáp số tại t = {bt['T']:g} với h = {h:g}. Giá trị cuối cùng tính được:")
    print(f"ĐÁP SỐ tại t = {t0 + xong * h:g}:  "
          + ",  ".join(f"{x} = {so(v, cs)}" for x, v in zip(ten, ds[-1])))

    if hoi_co_khong("\nKiểm tra lại bằng h/2 (để biết kết quả có đáng tin)?", "y"):
        print(f"   Giải lại với h/2 = {h / 2:g}. Phương pháp bậc {len(b)} nên chia đôi h thì sai số giảm cỡ "
              f"2^{len(b)} = {2 ** len(b)} lần;")
        print("   do đó độ chênh giữa hai kết quả xấp xỉ sai số của nghiệm với bước h.")
        ds2, _ = giai(bt, h / 2, 2 * N, c, A, b)
        if len(ds2) - 1 < 2 * N:
            print("   Với h/2 nghiệm vẫn bùng nổ -> cần giảm h nhiều hơn.")
        elif xong < N:
            print("   Với h/2 giải được: " + ", ".join(f"{x} = {so(v, cs)}" for x, v in zip(ten, ds2[-1])))
            print("   -> Bước h ban đầu quá lớn.")
        else:
            lech = 0.0
            for i, x in enumerate(ten):
                d = abs(ds[-1][i] - ds2[-1][i])
                lech = max(lech, d / max(1.0, abs(ds2[-1][i])))
                print(f"   {x}: h -> {so(ds[-1][i], cs)}   h/2 -> {so(ds2[-1][i], cs)}   chênh {d:.2e}")
            print("   -> " + ("Chênh lệch nhỏ: kết quả đáng tin." if lech < 1e-3
                            else "Chênh lệch LỚN: kết quả chưa đáng tin, hãy giảm h."))

    if hoi_co_khong("Lưu toàn bộ kết quả ra file CSV?"):
        tep = hoi("Tên file", "ket_qua.csv")
        with open(tep, "w", encoding="utf-8") as fo:
            fo.write("n,t," + ",".join(ten) + "," + ",".join(ten_k) + "\n")
            for n, Y in enumerate(ds):
                kk = ""
                if n < len(Ks) and Ks[n]:
                    kk = ",".join(repr(Ks[n][i][m]) for i in range(s_nac) for m in range(len(ten)))
                fo.write(f"{n},{t0 + n * h}," + ",".join(repr(v) for v in Y) + "," + kk + "\n")
        print(f"   Đã lưu {tep}")


# =====================================================================
# 7. CHƯƠNG TRÌNH CHÍNH
# =====================================================================

def main():
    print(GACH)
    print("GIẢI ODE BẰNG PHƯƠNG PHÁP RUNGE-KUTTA HIỆN")
    print(GACH)
    while True:
        s = hoi_so_nguyen("Số nấc s (1 = Euler, 2, 3, 4)", 4, 1, 4)
        al = []
        mac_dinh = {2: ["1/2"], 3: ["1/2", "3/4"], 4: ["1/2", "1/2", "1"]}.get(s, [])
        for i in range(2, s + 1):
            al.append(hoi_phan_so(f"α{i}", mac_dinh[i - 2]))
        try:
            c, A, b = xay_dung(s, al)
            break
        except LoiXayDung as e:
            print(f"\n!! {e}\nNhập lại.\n")
    in_cong_thuc(c, A, b)
    thu_lai(c, A, b)
    mien_on_dinh(c, A, b)
    while True:
        chay(c, A, b)
        if not hoi_co_khong("\nGiải bài khác với cùng công thức?"):
            break
    print("Kết thúc.")


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, EOFError):
        print("\nĐã dừng.")