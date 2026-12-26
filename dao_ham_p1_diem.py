# -*- coding: utf-8 -*-
"""
TÍNH GẦN ĐÚNG ĐẠO HÀM BẰNG CÔNG THỨC p+1 ĐIỂM  (Câu 24, 25, 26)

    y'(x_(k+m)) ≈ (1/h)·[c_0 y_k + c_1 y_(k+1) + ... + c_p y_(k+p)],     m = 0, 1, ..., p

  Câu 24: xây dựng công thức và công thức sai số ứng với p = 3; 4; 5
  Câu 26: thuật toán xác định hệ số c_0, ..., c_p             -> hàm he_so()
  Câu 25: tính đạo hàm tại mọi mốc nội suy của bảng dữ liệu    -> hàm tinh_dao_ham()

CÁCH DÙNG
    python dao_ham_p1_diem.py                      -> hỏi tên file dữ liệu và các giá trị p
    python dao_ham_p1_diem.py "data_Câu_19_1.xlsx" -> dùng file này với p = 3, 4, 5
    python dao_ham_p1_diem.py data.xlsx 2,4        -> chọn p khác
    python dao_ham_p1_diem.py vd                   -> ví dụ trong slide (công thức 3 điểm, p = 2)
FILE DỮ LIỆU: .xlsx (cột 1 là x, cột 2 là y) hoặc .csv/.txt (mỗi dòng: x y)
CUỐI CHƯƠNG TRÌNH in "BÀI LÀM ĐỂ CHÉP" (bản gọn để viết vào giấy thi)
KẾT QUẢ LƯU:  dao_ham_day_du.txt,  dao_ham_bai_lam.txt,  dao_ham_ket_qua.xlsx (hoặc .csv nếu chưa có openpyxl)
CẦN: Python 3.8 trở lên; openpyxl để đọc file .xlsx (pip install openpyxl)
"""
import os
import re
import sys
from fractions import Fraction as PS
from math import factorial

VI_DU = [(1, -0.641), (1.1, -0.498), (1.2, -0.34), (1.3, -0.165), (1.4, 0.028), (1.5, 0.241), (1.6, 0.477),
         (1.7, 0.737), (1.8, 1.025), (1.9, 1.343), (2, 1.695)]
P_MAX = 8
DUOI = str.maketrans("0123456789+-k", "₀₁₂₃₄₅₆₇₈₉₊₋ₖ")
TREN = str.maketrans("0123456789+-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻")


# =====================================================================
#      CÂU 26. XÁC ĐỊNH HỆ SỐ CỦA CÔNG THỨC p+1 ĐIỂM
# =====================================================================
def he_so(p, m):
    """INPUT : p (số điểm trừ 1), m (vị trí cần tính đạo hàm, 0 <= m <= p).
       OUTPUT: c_0..c_p (phân số đúng) để y'(x_(k+m)) ≈ (1/h)·Σ c_i y_(k+i);  hệ số sai số C."""
    c = [PS(0)] * (p + 1)
    for i in range(p + 1):
        if i != m:
            c[i] = PS(1, i - m)
            for j in range(p + 1):
                if j != i and j != m:
                    c[i] *= PS(m - j, i - j)
    c[m] = -sum(c)                                                    # vì tổng các hệ số bằng 0
    C = PS((-1) ** (p - m) * factorial(m) * factorial(p - m), factorial(p + 1))
    for s in range(p + 1):                                            # kiểm tra: đúng với đa thức bậc <= p
        if sum(c[i] * (i - m) ** s for i in range(p + 1)) != (1 if s == 1 else 0):
            raise ArithmeticError("Hệ số sai, kiểm tra lại thuật toán.")
    return c, C


def he_so_khong_deu(x, m):
    """Mốc không cách đều: y'(x_m) ≈ Σ c_i y_i (hệ số đã chứa sẵn khoảng cách mốc)."""
    n = len(x)
    c = [0.0] * n
    for i in range(n):
        if i != m:
            c[i] = 1 / (x[i] - x[m])
            for j in range(n):
                if j != i and j != m:
                    c[i] *= (x[m] - x[j]) / (x[i] - x[j])
    c[m] = -sum(c)
    return c


# =====================================================================
#      CÂU 25. ĐẠO HÀM TẠI CÁC MỐC NỘI SUY CỦA BẢNG DỮ LIỆU
# =====================================================================
def chon_moc(s, n, p):
    """Chọn p+1 mốc liên tiếp x_k..x_(k+p) chứa x_s, sao cho x_s gần giữa nhất. Trả về k, m = s - k."""
    k = max(0, min(s - p // 2, n - p))
    return k, s - k


def buoc_luoi(x):
    """Trả về h nếu các mốc cách đều, ngược lại trả về None."""
    n = len(x) - 1
    h = (x[-1] - x[0]) / n
    return h if all(abs(x[i + 1] - x[i] - h) <= 1e-8 * max(abs(h), abs(x[i])) for i in range(n)) else None


def tinh_dao_ham(x, y, p):
    """INPUT : bảng (x_s, y_s), s = 0..n;  p.     OUTPUT: danh sách (k, m, y'(x_s)), s = 0..n."""
    n, h = len(x) - 1, buoc_luoi(x)
    bang_c = [he_so(p, m)[0] for m in range(p + 1)] if h else None
    kq = []
    for s in range(n + 1):
        k, m = chon_moc(s, n, p)
        if h:
            d = sum(float(bang_c[m][i]) * y[k + i] for i in range(p + 1)) / h
        else:
            c = he_so_khong_deu(x[k:k + p + 1], m)
            d = sum(c[i] * y[k + i] for i in range(p + 1))
        kq.append((k, m, d))
    return kq


def sai_so(x, y, p, kq, eps):
    """Với mốc cách đều: ước lượng |sai số công thức| tại từng mốc, cận sai số do làm tròn y, M_(p+1).
       f^(p+1) được thay bằng sai phân Δ^(p+1)y / h^(p+1) nên cần ít nhất p+2 mốc."""
    n, h = len(x) - 1, buoc_luoi(x)
    if not h or n < p + 1: return None
    D = list(y)
    for _ in range(p + 1):
        D = [D[i + 1] - D[i] for i in range(len(D) - 1)]
    M = max(abs(d) for d in D) / h ** (p + 1)
    R, T = [], []
    for k, m, _ in kq:
        c, C = he_so(p, m)
        R.append(abs(float(C) * D[min(k, len(D) - 1)] / h))
        T.append(eps * float(sum(abs(t) for t in c)) / h)
    # số làm tròn của y có thể làm Δ^(p+1)y sai tới 2^(p+1)·eps: nếu cỡ này lấn át M thì ước lượng từng mốc vô nghĩa
    return dict(R=R, T=T, M=M, nhieu=2 ** (p + 1) * eps / h ** (p + 1) > 0.5 * M)


# =====================================================================
#                        ĐỌC DỮ LIỆU
# =====================================================================
def doc_file(ten):
    """Lấy các dòng có hai số đầu tiên; bỏ dòng trống và dòng tiêu đề."""
    if ten.lower().endswith((".xlsx", ".xlsm")):
        try:
            from openpyxl import load_workbook
        except ImportError:
            raise ValueError("Máy chưa có openpyxl để đọc .xlsx: chạy  pip install openpyxl")
        ws = load_workbook(ten, data_only=True).worksheets[0]
        dong = [[v for v in r if isinstance(v, (int, float)) and not isinstance(v, bool)]
                for r in ws.iter_rows(values_only=True)]
    else:
        dong = []
        with open(ten, encoding="utf-8-sig") as f:
            for s in f:
                try:
                    dong.append([float(t) for t in re.split(r"[;,\s]+", s.strip()) if t])
                except ValueError:
                    continue
    return [(float(r[0]), float(r[1])) for r in dong if len(r) >= 2]


def chuan_bi(bang, ps):
    bang = sorted(bang)
    x, y = [t[0] for t in bang], [t[1] for t in bang]
    if any(x[i] == x[i + 1] for i in range(len(x) - 1)):
        raise ValueError("Có hai mốc x trùng nhau, kiểm tra lại dữ liệu.")
    for p in ps:
        if not 1 <= p <= P_MAX: raise ValueError(f"p phải nằm trong 1..{P_MAX}.")
        if len(x) < p + 1: raise ValueError(f"p = {p} cần ít nhất {p + 1} mốc, bảng chỉ có {len(x)} mốc.")
    chu_so = max(len((f"{v:.12f}".rstrip("0").split(".") + [""])[1]) for v in y)     # y cho với mấy chữ số thập phân
    return x, y, chu_so


# =====================================================================
#                     VIẾT CÔNG THỨC
# =====================================================================
def duoi(s):
    return str(s).translate(DUOI)


def yk(i):
    return "y" + duoi("k" if i == 0 else f"k+{i}")


def xk(i):
    return "x" + duoi("k" if i == 0 else f"k+{i}")


def mau_chung(c):
    """c_i = a_i/D với a_i nguyên, D nguyên dương nhỏ nhất."""
    D = 1
    for t in c:
        D = D * t.denominator // __import__("math").gcd(D, t.denominator)
    return [int(t * D) for t in c], D


def tong(a, ten):
    """Tổng a_i·ten_i, bỏ số hạng 0."""
    s = ""
    for ai, t in zip(a, ten):
        if ai == 0: continue
        s += (" - " if ai < 0 else " + ") if s else ("-" if ai < 0 else "")
        s += ("" if abs(ai) == 1 else f"{abs(ai)}") + t
    return s


def ct(p, m):
    c, _ = he_so(p, m)
    a, D = mau_chung(c)
    return f"y'({xk(m)}) ≈ 1/({'' if D == 1 else D}h)·[{tong(a, [yk(i) for i in range(p + 1)])}]".replace("1/(h)", "1/h")


def ct_sai_so(p, m):
    C = he_so(p, m)[1]
    a, b = abs(C.numerator), C.denominator
    tu = ("" if a == 1 else str(a)) + "h" + ("" if p == 1 else str(p).translate(TREN))
    return ("-" if C < 0 else "") + (f"({tu}/{b})" if b > 1 else tu) + f"·f⁽{str(p + 1).translate(TREN)}⁾(ξ)"


def da_thuc(a, x="t"):
    """Đa thức hệ số nguyên a[0] + a[1]t + ..., viết từ bậc cao xuống."""
    b = len(a) - 1
    if b == 0: return str(a[0])
    return tong(a[::-1], [x + (str(i).translate(TREN) if i > 1 else "") if i else "" for i in range(b, -1, -1)]) \
        if abs(a[0]) != 1 else tong(a[:0:-1], [x + (str(i).translate(TREN) if i > 1 else "") for i in range(b, 0, -1)]) \
        + (" + 1" if a[0] == 1 else " - 1")


def co_so(p, i):
    """L_i(t) = ∏(t - j)/(i - j): trả về dạng tích, mẫu số và đạo hàm tử số."""
    tu, mau = [1], 1
    for j in range(p + 1):
        if j != i:
            tu = [(tu[s - 1] if s else 0) - j * (tu[s] if s < len(tu) else 0) for s in range(len(tu) + 1)]
            mau *= i - j
    tich = "".join("t" if j == 0 else f"(t - {j})" for j in range(p + 1) if j != i)
    return tich, mau, [s * tu[s] for s in range(1, len(tu))]


def day(a, b):
    """1, ..., b"""
    return ", ".join(map(str, range(a, b + 1))) if b - a < 3 else f"{a}, ..., {b}"


def loai(p, m):
    return "cận trái" if m == 0 else "cận phải" if m == p else "trung tâm" if 2 * m == p else ""


def sn(v, le=7):
    s = f"{v:.{le}f}".rstrip("0").rstrip(".")
    return "0" if s in ("-0", "") else s


def thay_so(x, y, h, p, k, m, d):
    """Các dòng thay số tính y'(x_(k+m)) từ các mốc x_k..x_(k+p)."""
    a, D = mau_chung(he_so(p, m)[0])
    s = ""
    for i, ai in enumerate(a):
        if ai == 0: continue
        s += (" - " if ai < 0 else " + ") if s else ("-" if ai < 0 else "")
        v = y[k + i]
        s += ("" if abs(ai) == 1 else f"{abs(ai)}·") + (f"({sn(v)})" if v < 0 else sn(v))
    T = sum(ai * y[k + i] for i, ai in enumerate(a))
    return [f"y'({sn(x[k + m])}) ≈ 1/({'' if D == 1 else f'{D}·'}{sn(h)})·[{s}]", f"      = {sn(T)}/{sn(D * h)} = {d:.6f}"]


# =====================================================================
#                      CÁC ĐOẠN LỜI GIẢI
# =====================================================================
def cau_24(out, ps, gon=False):
    out("CÂU " + ("24. " if ps == [3, 4, 5] else "24 (áp dụng cho p = " + ", ".join(map(str, ps)) + "). ")
        + "XÂY DỰNG CÔNG THỨC p+1 ĐIỂM VÀ CÔNG THỨC SAI SỐ")
    out("")
    out("1. Đa thức nội suy")
    out("   Lấy p+1 mốc cách đều xₖ, xₖ₊₁, ..., xₖ₊ₚ, bước h, yᵢ = f(xᵢ). Đặt x = xₖ + th, 0 ≤ t ≤ p.")
    out("   Đa thức nội suy Lagrange bậc p:")
    out("      P(xₖ + th) = Σ yₖ₊ᵢ·Lᵢ(t)  (i = 0..p),     Lᵢ(t) = ∏ (t - j)/(i - j)  (j = 0..p, j ≠ i)")
    out("2. Công thức đạo hàm")
    out("   Thay f' bằng P'. Vì dx = h·dt nên d/dx = (1/h)·d/dt. Tại mốc xₖ₊ₘ (t = m, m = 0..p):")
    out("      y'(xₖ₊ₘ) ≈ (1/h)·Σ cᵢ·yₖ₊ᵢ  (i = 0..p),     cᵢ = Lᵢ'(m)")
    out("   Lấy đạo hàm của tích rồi thay t = m:")
    out("      i ≠ m:  cᵢ = 1/(i - m) · ∏ (m - j)/(i - j)   (j = 0..p, j ≠ i, j ≠ m)")
    out("              (mọi số hạng còn chứa thừa số t - m đều bằng 0 tại t = m)")
    out("      i = m:  cₘ = -(tổng các cᵢ còn lại)          (vì đạo hàm của hàm hằng bằng 0)")
    out("3. Công thức sai số")
    out("   Sai số nội suy:  f(x) - P(x) = f⁽ᵖ⁺¹⁾(ξ)/(p+1)! · ω(x),   ω(x) = (x - xₖ)(x - xₖ₊₁)...(x - xₖ₊ₚ)")
    out("   Lấy đạo hàm rồi thay x = xₖ₊ₘ. Vì ω(xₖ₊ₘ) = 0 nên chỉ còn số hạng chứa ω'(xₖ₊ₘ):")
    out("      R = f'(xₖ₊ₘ) - P'(xₖ₊ₘ) = f⁽ᵖ⁺¹⁾(ξ)/(p+1)! · ω'(xₖ₊ₘ)")
    out("      ω'(xₖ₊ₘ) = hᵖ·∏ (m - j)  (j ≠ m)  = hᵖ·(-1)ᵖ⁻ᵐ·m!·(p-m)!")
    out("      ⇒  R = (-1)ᵖ⁻ᵐ·[m!(p-m)!/(p+1)!]·hᵖ·f⁽ᵖ⁺¹⁾(ξ),   ξ ∈ (xₖ; xₖ₊ₚ)")
    out("      ⇒  |R| ≤ [m!(p-m)!/(p+1)!]·Mₚ₊₁·hᵖ,   Mₚ₊₁ = max|f⁽ᵖ⁺¹⁾(x)|.  Công thức có cấp chính xác p.")
    for z, p in enumerate(ps):
        out("")
        out(f"{4 + z}. Trường hợp p = {p} (công thức {p + 1} điểm)")
        if not gon or z == 0:
            out("   Các đa thức cơ sở và đạo hàm:")
            for i in range(p + 1):
                tich, mau, dt = co_so(p, i)
                am = "-" if mau < 0 else ""
                out(f"      L{duoi(i)}(t) = {am}{tich}/{abs(mau)}".ljust(57) + f"L{duoi(i)}'(t) = {am}({da_thuc(dt)})/{abs(mau)}")
            m = 0
            a, D = mau_chung(he_so(p, m)[0])
            out(f"   Thay t = 0:  " + ";  ".join(f"c{duoi(i)} = {t}" for i, t in enumerate(he_so(p, 0)[0])) + ".")
            out(f"   Quy đồng mẫu số {D} được công thức với m = 0. Thay t = {day(1, p)} được các công thức còn lại:")
        else:
            out("   Làm tương tự, ta được:")
        for m in range(p + 1):
            out(f"   m = {m}:  {ct(p, m)}" + (f"   ({loai(p, m)})" if loai(p, m) else ""))
            out(f"           R = {ct_sai_so(p, m)}")


def cau_26(out):
    out("CÂU 26. THUẬT TOÁN XÁC ĐỊNH HỆ SỐ CỦA CÔNG THỨC p+1 ĐIỂM")
    out("")
    for s in ["   INPUT : p ≥ 1;  m (vị trí mốc cần tính đạo hàm, 0 ≤ m ≤ p)",
              "   OUTPUT: c₀, ..., cₚ để y'(xₖ₊ₘ) ≈ (1/h)·Σ cᵢ yₖ₊ᵢ;  hệ số sai số C để R = C·hᵖ·f⁽ᵖ⁺¹⁾(ξ)",
              "   B1. S = 0",
              "   B2. Với i = 0, 1, ..., p, i ≠ m:",
              "          c = 1/(i - m)",
              "          Với j = 0, 1, ..., p, j ≠ i, j ≠ m:   c = c·(m - j)/(i - j)",
              "          cᵢ = c;   S = S + c",
              "   B3. cₘ = -S",
              "   B4. C = (-1)ᵖ⁻ᵐ·m!·(p-m)!/(p+1)!",
              "   B5. Kiểm tra: Σ cᵢ(i-m)ˢ = 0 với s = 0, 2, 3, ..., p  và bằng 1 với s = 1. Xuất c₀, ..., cₚ, C."]:
        out(s)


def thuat_toan_25(out):
    out("THUẬT TOÁN")
    for s in ["   INPUT : bảng (xₛ, yₛ), s = 0, 1, ..., n, các mốc cách đều, x tăng dần;  p với 1 ≤ p ≤ n",
              "   OUTPUT: dₛ ≈ y'(xₛ), s = 0, 1, ..., n",
              "   B1. h = (xₙ - x₀)/n. Nếu các mốc không cách đều: xem chú ý bên dưới.",
              "   B2. Với m = 0, 1, ..., p: gọi thuật toán Câu 26 được các hệ số c⁽ᵐ⁾₀, ..., c⁽ᵐ⁾ₚ",
              "   B3. Với s = 0, 1, ..., n:",
              "          k = max(0, min(s - [p/2], n - p))        ([p/2] là phần nguyên)",
              "          m = s - k",
              "          dₛ = (c⁽ᵐ⁾₀yₖ + c⁽ᵐ⁾₁yₖ₊₁ + ... + c⁽ᵐ⁾ₚyₖ₊ₚ)/h",
              "   B4. Xuất bảng (xₛ, dₛ).",
              "   Cách chọn k ở B3 để xₛ nằm gần giữa các mốc nhất, khi đó |C| nhỏ nhất. Ở hai đầu bảng",
              "   không lấy giữa được nên tự chuyển sang công thức cận trái, cận phải.",
              "   Chú ý (mốc không cách đều): thay i, j, m trong Câu 26 bằng xₖ₊ᵢ, xₖ₊ⱼ, xₖ₊ₘ và không chia cho h."]:
        out(s)


def giai(bang, ps, nguon):
    x, y, chu_so = chuan_bi(bang, ps)
    n, h, eps = len(x) - 1, buoc_luoi(x), 0.5 * 10.0 ** -chu_so
    KQ = {p: tinh_dao_ham(x, y, p) for p in ps}
    SS = {p: sai_so(x, y, p, KQ[p], eps) for p in ps}
    day_du, bai = [], []

    def out(s=""):
        print(s)
        day_du.append(s)
    v = bai.append
    ke = "=" * 100
    out(ke)
    out("TÍNH GẦN ĐÚNG ĐẠO HÀM BẰNG CÔNG THỨC p+1 ĐIỂM,  p = " + ", ".join(map(str, ps)))
    out(ke)
    cau_24(out, ps)
    out("\n   Bảng hệ số cᵢ (kiểm tra: tổng mỗi hàng bằng 0):")
    for p in ps:
        hd = f"   {'p':>3} {'m':>3}" + "".join(f"{'c' + duoi(i):>10}" for i in range(p + 1)) + f"{'C (sai số)':>14}"
        out(hd)
        out("   " + "-" * (len(hd) - 3))
        for m in range(p + 1):
            c, C = he_so(p, m)
            out(f"   {p:>3} {m:>3}" + "".join(f"{str(t):>10}" for t in c) + f"{str(C):>14}")
    out("\n" + ke)
    cau_26(out)
    p, m = ps[0], 1
    c, C = he_so(p, m)
    out(f"\n   VÍ DỤ CHẠY TAY: p = {p}, m = {m}")
    for i in range(p + 1):
        if i != m:
            js = [j for j in range(p + 1) if j not in (i, m)]
            out(f"      i = {i}:  c{duoi(i)} = 1/({i} - {m})" + "".join(f" · ({m} - {j})/({i} - {j})" for j in js) + f" = {c[i]}")
    out(f"      c{duoi(m)} = -({' + '.join(f'({c[i]})' for i in range(p + 1) if i != m)}) = {c[m]}")
    out(f"      C = {'-' if (p - m) % 2 else ''}{m}!·{p - m}!/{p + 1}! = {C}")
    out(f"      ⇒ {ct(p, m)},   R = {ct_sai_so(p, m)}")
    out("\n" + ke)
    out("CÂU 25. TÍNH ĐẠO HÀM TẠI CÁC MỐC NỘI SUY CỦA BẢNG DỮ LIỆU")
    out("")
    thuat_toan_25(out)

    def ap_dung(ghi, gon):
        ghi("")
        ghi(f"ÁP DỤNG cho {nguon}")
        ghi(f"   {n + 1} mốc, x₀ = {sn(x[0])}, x{duoi(n)} = {sn(x[-1])}; y cho với {chu_so} chữ số thập phân.")
        if h is None:
            ghi("   Các mốc KHÔNG cách đều nên dùng hệ số tính theo từng nhóm mốc (chú ý của thuật toán).")
        else:
            ghi(f"   Các mốc cách đều, h = (x{duoi(n)} - x₀)/n = ({sn(x[-1])} - {sn(x[0])})/{n} = {sn(h)}.")
            for p in ps:
                r = p // 2
                ghi(f"\n   * p = {p} ({p + 1} điểm)")
                nhom = [(0, f"mốc đầu x₀ = {sn(x[0])}")]
                if n > p: nhom.append((n // 2, f"mốc giữa x{duoi(n // 2)} = {sn(x[n // 2])}"))
                nhom.append((n, f"mốc cuối x{duoi(n)} = {sn(x[n])}"))
                for s, t in nhom:
                    k, m, d = KQ[p][s]
                    ghi(f"     - Tại {t}: k = {k}, m = {m}")
                    for u in thay_so(x, y, h, p, k, m, d):
                        ghi("          " + u)
                if n > p and not gon:
                    ghi(f"     Các mốc s = {day(r, n - p + r)} dùng m = {r}"
                        + (f"; {r} mốc đầu dùng m = {day(0, r - 1)}" if r else "")
                        + f"; {p - r} mốc cuối dùng m = {day(r + 1, p)}.")
        ghi("")
        ghi("   Kết quả" + (" tại một số mốc (đủ mọi mốc trong file kết quả)" if gon and n > 24 else " tại mọi mốc") + ":")
        co = {p: bool(SS[p]) and not SS[p]["nhieu"] and not gon for p in ps}
        hd = f"   {'s':>4} {'xₛ':>8} {'yₛ':>14}" + "".join(f" {f'y′ (p = {p})':>14}" + (f" {'|R| ≈':>9}" if co[p] else "") for p in ps)
        ghi(hd)
        ghi("   " + "-" * (len(hd) - 3))
        chi = range(n + 1) if not gon or n <= 24 else sorted({0, 1, 2, 3, n - 3, n - 2, n - 1, n} | {round(n * i / 14) for i in range(15)})
        for s in chi:
            ghi(f"   {s:>4} {sn(x[s]):>8} {y[s]:>14.{chu_so}f}"
                + "".join(f" {KQ[p][s][2]:>14.6f}" + (f" {SS[p]['R'][s]:>9.1e}" if co[p] else "") for p in ps))
        if all(SS.values()):
            ghi("")
            ghi("   Đánh giá sai số")
            ghi("   f chỉ cho dưới dạng bảng nên thay f⁽ᵖ⁺¹⁾(ξ) bằng Δᵖ⁺¹y/hᵖ⁺¹ (sai phân cấp p+1).")
            ghi(f"   Ngoài sai số công thức R còn sai số do yₛ làm tròn (≤ ε = {eps:g}):  |r| ≤ (ε/h)·Σ|cᵢ|.")
            hd = f"   {'p':>4} {'Mₚ₊₁ ≈':>12} {'max|R| ở giữa ≈':>19} {'max|R| ở đầu ≈':>17} {'|r| ở giữa ≤':>14} {'|r| ở hai đầu ≤':>17}"
            ghi(hd)
            ghi("   " + "-" * (len(hd) - 3))
            nhieu = []
            for p in ps:
                S = SS[p]
                Cg, Cd = abs(float(he_so(p, p // 2)[1])), abs(float(he_so(p, 0)[1]))
                ghi(f"   {p:>4} {S['M']:>12.4g} {Cg * h ** p * S['M']:>19.1e} {Cd * h ** p * S['M']:>17.1e}"
                    f" {S['T'][n // 2]:>14.1e} {S['T'][0]:>17.1e}")
                if S["nhieu"]: nhieu.append(p)
            if nhieu:
                ghi(f"   Với p = {', '.join(map(str, nhieu))}: sai phân cấp cao bị ảnh hưởng mạnh bởi số làm tròn trong bảng"
                    " nên Mₚ₊₁ và |R| ở đây có thể lớn hơn thực tế; bảng trên không ghi |R| từng mốc cho p này.")
            to = [p for p in ps if SS[p]["T"][0] > abs(float(he_so(p, 0)[1])) * h ** p * SS[p]["M"]]
            ghi("   Nhận xét: tăng p thì sai số công thức giảm (cỡ hᵖ); ở hai đầu bảng sai số lớn hơn ở giữa.")
            if to: ghi(f"   Ở hai đầu bảng với p = {', '.join(map(str, to))}, sai số làm tròn đã lớn hơn sai số công thức: tăng p nữa hầu như không giảm thêm sai số.")
    ap_dung(out, False)
    v("Bài làm")
    v("")
    cau_24(v, ps, True)
    v("")
    v("CÂU 25. TÍNH ĐẠO HÀM TẠI CÁC MỐC NỘI SUY CỦA BẢNG DỮ LIỆU")
    v("")
    thuat_toan_25(v)
    ap_dung(v, True)
    v("")
    cau_26(v)

    with open("dao_ham_day_du.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(day_du) + "\n")
    with open("dao_ham_bai_lam.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(bai) + "\n")
    ten = luu_bang(x, y, ps, KQ, SS, chu_so)
    print("\n" + "#" * 100)
    print("#  BÀI LÀM ĐỂ CHÉP  (bản gọn, số liệu lấy từ kết quả ở trên)")
    print("#" * 100 + "\n")
    print("\n".join(bai))
    print("\n" + "-" * 100)
    print("SOÁT LẠI TRƯỚC KHI NỘP (không chép phần này)")
    print("  [ ] Tổng các hệ số trong mỗi công thức bằng 0")
    print("  [ ] Mốc đầu dùng công thức cận trái (m = 0), mốc cuối dùng cận phải (m = p)")
    print("  [ ] Đã chia cho h; công thức sai số có hᵖ và đạo hàm cấp p+1")
    print("-" * 100)
    print(f"Đã lưu: dao_ham_day_du.txt, dao_ham_bai_lam.txt, {ten}")
    return x, y, KQ, SS


def luu_bang(x, y, ps, KQ, SS, chu_so):
    dau = ["s", "x", "y"]
    for p in ps:
        dau += [f"k (p={p})", f"m (p={p})", f"y' (p={p})"] + ([f"|R| ước lượng (p={p})"] if SS[p] and not SS[p]["nhieu"] else [])
    hang = []
    for s in range(len(x)):
        r = [s, round(x[s], 10), y[s]]
        for p in ps:
            k, m, d = KQ[p][s]
            r += [k, m, round(d, 8)] + ([SS[p]["R"][s]] if SS[p] and not SS[p]["nhieu"] else [])
        hang.append(r)
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Alignment, Font
        from openpyxl.utils import get_column_letter
    except ImportError:
        with open("dao_ham_ket_qua.csv", "w", encoding="utf-8-sig") as f:
            f.write("\n".join(",".join(map(str, r)) for r in [dau] + hang) + "\n")
        return "dao_ham_ket_qua.csv"
    wb = Workbook()
    ws = wb.active
    ws.title = "Dao ham"
    for r in [dau] + hang:
        ws.append(r)
    for j, t in enumerate(dau, 1):
        o = ws.cell(1, j)
        o.font, o.alignment = Font(bold=True), Alignment(horizontal="center", vertical="center", wrap_text=True)
        ws.column_dimensions[get_column_letter(j)].width = 7 if t[0] in "skm" else 14
        dd = "0.00E+00" if t[0] == "|" else "0.000000" if t.startswith("y'") else "0." + "0" * chu_so if t == "y" else "General"
        for i in range(2, len(hang) + 2):
            ws.cell(i, j).number_format = dd
    ws.freeze_panes = "D2"
    wb.save("dao_ham_ket_qua.xlsx")
    return "dao_ham_ket_qua.xlsx"


# =====================================================================
#                          NHẬP DỮ LIỆU
# =====================================================================
def doc_ps(s):
    ps = sorted({int(t) for t in re.split(r"[;,\s]+", s.strip()) if t})
    if not ps: raise ValueError("Chưa nhập p.")
    return ps


def nhap():
    co = [f for f in sorted(os.listdir(".")) if f.lower().endswith((".xlsx", ".csv")) and not f.startswith(("dao_ham", "~$"))]
    if co: print("File dữ liệu trong thư mục này: " + ";  ".join(co))
    md = co[0] if co else None
    s = input("Tên file dữ liệu ('vd' = ví dụ trong slide, 'tay' = nhập bằng tay)"
              + (f" [Enter = {md}]" if md else "") + ": ").strip().strip('"') or md or "tay"
    if s == "tay":
        print("Nhập mỗi dòng một cặp  x y ; dòng trống để kết thúc.")
        bang = []
        while True:
            t = input("  x y = ").strip()
            if not t: break
            try:
                a, b = (float(u) for u in re.split(r"[;,\s]+", t))
                bang.append((a, b))
            except ValueError:
                print("   ! Cần đúng hai số, ví dụ: 1.1 2.04")
        nguon = "bảng dữ liệu nhập bằng tay"
    else:
        bang, nguon = lay(s)
    md = "2" if s == "vd" else "3,4,5"
    return bang, doc_ps(input(f"Các giá trị p, cách nhau dấu phẩy [Enter = {md}]: ").strip() or md), nguon


def lay(s):
    if s == "vd": return VI_DU, "bảng dữ liệu của ví dụ trong slide"
    if not os.path.exists(s): raise ValueError(f"Không thấy file {s}. Đặt file cùng thư mục với chương trình.")
    return doc_file(s), f"file {os.path.basename(s)}"


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    try:
        if len(sys.argv) > 1:
            bang, nguon = lay(sys.argv[1])
            ps = doc_ps(sys.argv[2] if len(sys.argv) > 2 else "2" if sys.argv[1] == "vd" else "3,4,5")
        else:
            bang, ps, nguon = nhap()
        if len(bang) < 2: raise ValueError("Không đọc được bảng số: cần cột 1 là x, cột 2 là y.")
        giai(bang, ps, nguon)
    except ValueError as e:
        sys.exit(f"! {e}")


if __name__ == "__main__":
    main()
