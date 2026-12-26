# -*- coding: utf-8 -*-
"""
GIẢI BÀI TOÁN CAUCHY - NHÓM PHƯƠNG PHÁP EULER (trình bày theo slide "PTVP - Euler")
    Euler hiện :  y(n+1) = y(n) + h f(x(n), y(n))
    Euler ẩn   :  y(n+1) = y(n) + h f(x(n+1), y(n+1))
    Hình thang :  y(n+1) = y(n) + h/2 [ f(x(n), y(n)) + f(x(n+1), y(n+1)) ]

  Bài toán 1: hệ 1-3 phương trình cấp 1        Y' = F(t, Y),  Y(t0) = Y0,  t in [t0, T]
  Bài toán 2: phương trình cấp k (k <= 3)      y^(k) = f(t, y, y', y'')

CÁC BƯỚC TRONG LỜI GIẢI
    1. Nhận dạng, đưa về hệ cấp 1       2. Lưới              3. Xây dựng ba công thức
    4. Miền ổn định tuyệt đối           5. Tính chi tiết (thay số) các bước đầu
    6. Bảng kết quả                     7. Sai số, cấp hội tụ, nhận xét

CÁCH DÙNG
    python giai_euler_chi_tiet.py          -> hỏi dữ liệu trên terminal
    python giai_euler_chi_tiet.py e        -> giải thẳng Câu 33e (có sẵn: a, b, c, d, e, f)
    python giai_euler_chi_tiet.py e lap    -> giải phương trình ẩn bằng lặp đơn thay cho Newton
    python giai_euler_chi_tiet.py m        -> vẽ miền ổn định tuyệt đối của ba công thức
CUỐI CHƯƠNG TRÌNH in "BÀI LÀM ĐỂ CHÉP" (bản gọn để viết vào giấy thi)
KẾT QUẢ LƯU:  ket_qua_<tên>.txt (bản đầy đủ),  bai_lam_euler_<tên>.txt (bản gọn),
              ket_qua_<tên>.csv (mọi bước),  do_thi_<tên>.png
CÁCH VIẾT BIỂU THỨC: x^2 hoặc x**2; nhân phải có dấu *; dùng được exp, sin, cos, tan, ln (= log),
    sqrt, pi, abs, sinh, cosh, tanh, atan. Phương trình cấp cao viết y', y''  (ví dụ (t+y)*cos(1+y')).
CẦN: numpy (bắt buộc); scipy (nghiệm tham chiếu) và matplotlib (đồ thị) có thì dùng, không có vẫn chạy.
"""
import ast
import re
import sys
from types import SimpleNamespace
import numpy as np

# =====================================================================
#                     ĐỀ CÓ SẴN - CÂU 33
# =====================================================================
DU_LIEU = {
    "a": dict(loai="he", ten=["y"], f=["-2*y"], x0=[1], t0=0, T=100, h=0.1, chinh_xac="exp(-2*t)"),
    "b": dict(loai="he", ten=["y"], f=["t*y^3*sin(t+y)"], x0=[-0.2], t0=0, T=10, h=0.1),
    "c": dict(loai="cap", cap=2, f="(t+y)*cos(1+y')", x0=[1, -1], t0=0, T=20, h=0.1),
    "d": dict(loai="cap", cap=3, f="(1+t*y')*sin(1+y*y')/(1+y^2+(y'')^2)", x0=[1, 0.5, -1], t0=0, T=10, h=0.05),
    "e": dict(loai="he", ten=["x", "y"], f=["0.5*x*(1-x) - 0.15*x*y", "-0.3*y + 0.2*x*y"],
              x0=[0.7, 0.5], t0=0, T=2000, h=0.1,
              ghi_chu="Đây là mô hình hệ thú mồi: x là số con mồi, y là số thú săn mồi."),
    "f": dict(loai="he", ten=["x", "y", "z"],
              f=["0.4*x*(1-x/20) + 0.4*y - 0.3*x*z", "0.7*y*(1-y/25) - 0.4*y - 0.4*y*z", "-0.3*z + 0.35*(x+y)*z"],
              x0=[12, 18, 8], t0=0, T=1500, h=0.1),
}
CO_CHU_THICH = True    # False: bỏ các khối chú thích (kí hiệu, phương pháp), chỉ in công thức và số
SO_DONG_BANG = 20      # số dòng (xấp xỉ) của bảng kết quả
SO_BUOC_CHI_TIET = 2   # số bước đầu tính chi tiết (thay số)
TOL = 1e-12            # sai số dừng khi giải phương trình ẩn
PP = ["Euler hiện", "Euler ẩn", "Hình thang"]
KH = ["EH", "EA", "HT"]
_NS = {"exp": np.exp, "sin": np.sin, "cos": np.cos, "tan": np.tan, "log": np.log, "ln": np.log, "sqrt": np.sqrt,
       "pi": np.pi, "abs": abs, "sinh": np.sinh, "cosh": np.cosh, "tanh": np.tanh, "atan": np.arctan, "sign": np.sign}


# =====================================================================
#        BIỂU THỨC: ĐỌC, TÍNH ĐẠO HÀM, VIẾT RA DẠNG ĐẸP, THAY SỐ
# =====================================================================
def doc(s):
    """Chuỗi -> cây biểu thức.  y'' -> w,  y' -> v,  ^ -> **."""
    s = s.replace("y''", " w ").replace("y'", " v ").replace("^", "**").strip()
    n = ast.parse(s, mode="eval").body
    for c in ast.walk(n):
        if isinstance(c, ast.Call) and not (isinstance(c.func, ast.Name) and callable(_NS.get(c.func.id))
                                            and len(c.args) == 1 and not c.keywords):
            raise ValueError("có hàm lạ hoặc thiếu dấu *")
        if not isinstance(c, (ast.BinOp, ast.UnaryOp, ast.Constant, ast.Name, ast.Call, ast.Load, ast.Add, ast.Sub,
                              ast.Mult, ast.Div, ast.Pow, ast.USub, ast.UAdd)):
            raise ValueError("có kí hiệu không dùng được")
        if isinstance(c, ast.Constant) and type(c.value) not in (int, float):
            raise ValueError("có hằng số không hợp lệ")
    return gop_am(n)


def gop_am(n):
    """-(2) -> hằng số -2; bỏ dấu + đứng một mình."""
    if isinstance(n, ast.UnaryOp):
        u = gop_am(n.operand)
        if isinstance(n.op, ast.UAdd):
            return u
        return so_(-u.value) if isinstance(u, ast.Constant) else ast.UnaryOp(ast.USub(), u)
    if isinstance(n, ast.BinOp):
        return ast.BinOp(gop_am(n.left), n.op, gop_am(n.right))
    if isinstance(n, ast.Call):
        return ast.Call(n.func, [gop_am(n.args[0])], [])
    return n


def so_(v):
    return ast.Constant(v)


def la(n, v=None):
    return isinstance(n, ast.Constant) and (v is None or n.value == v)


def cong(a, b):
    if la(a, 0): return b
    if la(b, 0): return a
    if la(a) and la(b): return so_(a.value + b.value)
    if isinstance(b, ast.UnaryOp): return ast.BinOp(a, ast.Sub(), b.operand)
    t = b                                             # a + (-2)x  ->  a - 2x
    while isinstance(t, ast.BinOp) and isinstance(t.op, (ast.Mult, ast.Div)):
        t = t.left
    if la(t) and t.value < 0: return ast.BinOp(a, ast.Sub(), doi_dau(b))
    return ast.BinOp(a, ast.Add(), b)


def doi_dau(n):
    if la(n): return so_(-n.value)
    if isinstance(n, ast.UnaryOp): return n.operand
    return nhan(so_(-1), n)


def tru(a, b):
    if la(a) and la(b): return so_(a.value - b.value)
    if la(b, 0): return a
    if la(a, 0): return doi_dau(b)
    return cong(a, doi_dau(b))


def nhan(*ds):
    """Tích: gom hằng số lên đầu, bỏ thừa số 1."""
    k, con = 1, []

    def them(n):
        nonlocal k
        if la(n): k *= n.value
        elif isinstance(n, ast.UnaryOp):
            k = -k
            them(n.operand)
        elif isinstance(n, ast.BinOp) and isinstance(n.op, ast.Mult):
            them(n.left)
            them(n.right)
        else: con.append(n)
    for d in ds:
        them(d)
    if k == 0: return so_(0)
    if not con: return so_(k)
    if k != 1 and k != -1: con.insert(0, so_(k))
    n = con[0]
    for c in con[1:]:
        n = ast.BinOp(n, ast.Mult(), c)
    return ast.UnaryOp(ast.USub(), n) if k == -1 else n


def chia(a, b):
    if la(a, 0): return so_(0)
    if la(b, 1): return a
    if la(a) and la(b) and b.value != 0 and len(f"{a.value / b.value!r}") <= 7:      # 1/20 -> 0.05
        return so_(a.value / b.value)
    return ast.BinOp(a, ast.Div(), b)


def mu_(a, b):
    if la(b, 0): return so_(1)
    if la(b, 1): return a
    if la(a) and la(b) and a.value != 0: return so_(a.value ** b.value)
    return ast.BinOp(a, ast.Pow(), b)


def goi(ten, n):
    return ast.Call(ast.Name(ten, ast.Load()), [n], [])


def co_bien(n, x):
    return any(isinstance(c, ast.Name) and c.id == x for c in ast.walk(n))


def dao_ham(n, x):
    """Đạo hàm riêng của biểu thức n theo biến x."""
    if not co_bien(n, x): return so_(0)
    if isinstance(n, ast.Name): return so_(1)
    if isinstance(n, ast.UnaryOp): return doi_dau(dao_ham(n.operand, x))
    if isinstance(n, ast.Call):
        u, d, f = n.args[0], dao_ham(n.args[0], x), n.func.id
        binh = lambda t: mu_(t, so_(2))
        if f == "ln" or f == "log": return chia(d, u)
        if f == "sqrt": return chia(d, nhan(so_(2), n))
        if f == "tan": return chia(d, binh(goi("cos", u)))
        if f == "tanh": return chia(d, binh(goi("cosh", u)))
        if f == "atan": return chia(d, cong(so_(1), binh(u)))
        if f == "sign": return so_(0)
        g = {"exp": n, "sin": goi("cos", u), "cos": nhan(so_(-1), goi("sin", u)), "sinh": goi("cosh", u),
             "cosh": goi("sinh", u), "abs": goi("sign", u)}[f]
        return nhan(d, g)
    a, b = n.left, n.right
    da, db = dao_ham(a, x), dao_ham(b, x)
    if isinstance(n.op, ast.Add): return cong(da, db)
    if isinstance(n.op, ast.Sub): return tru(da, db)
    if isinstance(n.op, ast.Mult): return cong(nhan(da, b), nhan(a, db))
    if isinstance(n.op, ast.Div):
        if la(db, 0): return chia(da, b)
        return chia(tru(nhan(da, b), nhan(a, db)), mu_(b, so_(2)))
    if la(db, 0): return nhan(b, mu_(a, tru(b, so_(1))), da)                      # u^c
    return nhan(n, cong(nhan(db, goi("ln", a)), chia(nhan(b, da), a)))             # u^v


def thay_0(n, x):
    """Thay biến x bằng 0 rồi rút gọn."""
    if isinstance(n, ast.Name): return so_(0) if n.id == x else n
    if isinstance(n, ast.UnaryOp): return doi_dau(thay_0(n.operand, x))
    if isinstance(n, ast.Call): return goi(n.func.id, thay_0(n.args[0], x)) if co_bien(n, x) else n
    if isinstance(n, ast.BinOp):
        g = {ast.Add: cong, ast.Sub: tru, ast.Mult: nhan, ast.Div: chia, ast.Pow: mu_}[type(n.op)]
        return g(thay_0(n.left, x), thay_0(n.right, x))
    return n


DUOI = str.maketrans("0123456789+n", "₀₁₂₃₄₅₆₇₈₉₊ₙ")
TREN = str.maketrans("0123456789+-s", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻ˢ")


def duoi(n):
    return str(n).translate(DUOI)


def lap(s):
    """Chỉ số vòng lặp viết phía trên: ⁽⁰⁾, ⁽ˢ⁾."""
    return "⁽" + str(s).translate(TREN) + "⁾"


def sg(v, le=6):
    """Số gọn: tối đa 6 chữ số thập phân, bỏ số 0 thừa; số quá nhỏ/lớn viết a·10ᵇ."""
    v = float(v)
    if not np.isfinite(v): return "không xác định"
    if v != 0 and (abs(v) < 1e-4 or abs(v) >= 1e7):
        a, b = f"{v:.{le - 1}e}".split("e")
        a = a.rstrip("0").rstrip(".")
        return f"{a}·10{str(int(b)).translate(TREN)}"
    if v != 0 and abs(v) < 0.1: return np.format_float_positional(float(f"{v:.{le}g}"), trim="-")   # đủ chữ số có nghĩa
    s = f"{v + 0.0:.{le}f}"
    return s.rstrip("0").rstrip(".") if "." in s else s


def ng(v):
    """Số trong phép tính: số âm thì đặt trong ngoặc."""
    return f"({sg(v)})" if v < 0 else sg(v)


def viet(n, ten=None, gia_tri=False):
    """Viết cây biểu thức giống chữ viết tay.  ten: tên hiển thị của từng biến (hoặc số nếu gia_tri)."""
    ten = ten or {}

    def bac_so(s):                                    # số âm hoặc a·10^b cần ngoặc khi đứng sau phép toán
        return 1.5 if s[0] == "-" else 2 if "·" in s else 5

    def p(n):
        if isinstance(n, ast.Constant):
            s = sg(n.value, 10)
            return s, bac_so(s)
        if isinstance(n, ast.Name):
            if n.id == "pi": return "π", 5
            s = ten.get(n.id, n.id)
            return s, bac_so(s) if gia_tri else 5
        if isinstance(n, ast.Call):
            u, f = p(n.args[0])[0], n.func.id
            return (f"|{u}|" if f == "abs" else f"√({u})" if f == "sqrt" else f"{'ln' if f == 'log' else f}({u})"), 5
        if isinstance(n, ast.UnaryOp):
            s, b = p(n.operand)
            return "-" + (s if b >= 2 else f"({s})"), 1.5
        (a, ba), (b, bb) = p(n.left), p(n.right)
        am = b[0] == "-"
        if isinstance(n.op, ast.Add): return f"{a} + " + (f"({b})" if am else b), 1
        if isinstance(n.op, ast.Sub): return f"{a} - " + (f"({b})" if am or bb < 2 else b), 1
        if isinstance(n.op, ast.Pow):
            e = n.right
            if la(e) and type(e.value) is int and 0 <= e.value < 100:
                m = str(e.value).translate(TREN)
                if isinstance(n.left, ast.Call) and n.left.func.id in ("sin", "cos", "tan", "sinh", "cosh"):
                    k = len(n.left.func.id)
                    return a[:k] + m + a[k:], 4
                return (a if ba >= 5 else f"({a})") + m, 4
            return (a if ba >= 5 else f"({a})") + "^" + (b if bb >= 5 else f"({b})"), 4
        a = a if ba >= 1.5 else f"({a})"
        if isinstance(n.op, ast.Mult):
            b = b if bb >= 2 and not am else f"({b})"
            dinh = not gia_tri and re.fullmatch(r"-?[\d.]+", a) and (b[0].isalpha() or b[0] == "(")
            s = a + ("" if dinh else "·") + b
        else:
            s = a + "/" + (b if bb > 2 else f"({b})")
        return s, 1.5 if s[0] == "-" else 2
    return p(n)[0]


def ma_hoa(cay):
    """Biên dịch danh sách cây thành một hàm trả về bộ giá trị."""
    n = ast.Expression(ast.Tuple([c for c in cay], ast.Load()))
    ma = compile(ast.fix_missing_locations(n), "<f>", "eval")
    k = len(cay)

    def tinh(ns):
        with np.errstate(all="ignore"):
            try:
                return np.array([float(v) for v in eval(ma, {"__builtins__": {}}, {**_NS, **ns})])
            except (OverflowError, ZeroDivisionError, ValueError, TypeError):
                return np.full(k, np.nan)
    return tinh


# =====================================================================
#                XÂY DỰNG BÀI TOÁN CAUCHY  Y' = F(t, Y)
# =====================================================================
def lap_bai(d):
    H = SimpleNamespace(d=d, t=d.get("bien", "t"))
    if d["loai"] == "he":
        H.ten, H.cay = list(d["ten"]), [doc(s) for s in d["f"]]
        H.hien = H.ten
    else:
        k = int(d["cap"])
        H.ten, H.hien = ["y", "v", "w"][:k], ["y", "y'", "y''"][:k]
        H.cay = [ast.Name(v, ast.Load()) for v in H.ten[1:]] + [doc(d["f"])]
    H.m = m = len(H.ten)
    H.dh = [[dao_ham(c, v) for v in H.ten] for c in H.cay]          # ma trận Jacobi dạng công thức
    fF, fJ = ma_hoa(H.cay), ma_hoa([c for hang in H.dh for c in hang])
    H.F = lambda t, Y: fF({H.t: float(t), **{v: float(Y[j]) for j, v in enumerate(H.ten)}})
    H.J = lambda t, Y: fJ({H.t: float(t), **{v: float(Y[j]) for j, v in enumerate(H.ten)}}).reshape(m, m)
    H.t0, H.T, H.h = float(d["t0"]), float(d["T"]), float(d["h"])
    H.N = int(round((H.T - H.t0) / H.h))
    H.Y0 = np.array(d["x0"], dtype=float)
    H.fi = ["f"] if m == 1 else ["f" + duoi(j + 1) for j in range(m)]
    H.V, H.Fv = (H.ten[0], "f") if m == 1 else ("Y", "F")
    # f = a(t) y + b(t): phương trình ẩn giải được bằng công thức
    H.tuyen = m == 1 and not co_bien(H.dh[0][0], H.ten[0])
    H.fa = ma_hoa([H.dh[0][0], thay_0(H.cay[0], H.ten[0])]) if H.tuyen else None
    H.yex = None
    if d.get("chinh_xac"):
        H.cx = doc(d["chinh_xac"])
        g = ma_hoa([H.cx])
        H.yex = lambda t: float(g({H.t: float(t)})[0])
    return H


# =====================================================================
#                    BA CÔNG THỨC (MỘT BƯỚC)
# =====================================================================
def giai_an(H, t1, c, th, Z0, cach, nk=None):
    """Giải Z = c + θ h F(t1, Z).  nk: nhật ký từng vòng lặp. Trả về (Z, số vòng, phải chuyển sang Newton?)."""
    Z, m, h = Z0.copy(), H.m, H.h
    if cach == "lap":
        for s in range(1, 301):
            moi = c + th * h * H.F(t1, Z)
            if nk is not None: nk.append((Z, None, None, None, moi))
            if np.max(np.abs(moi - Z)) <= TOL * (1 + np.max(np.abs(moi))): return moi, s, False
            if not np.all(np.isfinite(moi)): break
            Z = moi
        if nk is not None: nk.clear()
        Z, s, _ = giai_an(H, t1, c, th, Z0, "newton", nk)       # lặp đơn không hội tụ
        return Z, s, True
    for s in range(1, 101):
        G = Z - c - th * h * H.F(t1, Z)
        A = np.eye(m) - th * h * H.J(t1, Z)
        try:
            dZ = np.linalg.solve(A, G)
        except np.linalg.LinAlgError:
            dZ = np.full(m, np.nan)
        if not np.all(np.isfinite(dZ)): return np.full(m, np.nan), s, False
        if nk is not None: nk.append((Z, G, A, dZ, Z - dZ))
        Z = Z - dZ
        if np.max(np.abs(dZ)) <= TOL * (1 + np.max(np.abs(Z))): return Z, s, False
    return Z, 100, False


def mot_buoc(H, k, t, Y, cach, nk=None):
    """k = 0: Euler hiện, 1: Euler ẩn, 2: hình thang. Trả về (Y mới, dự báo, số vòng, chuyển Newton?)."""
    F = H.F(t, Y)
    Z0 = Y + H.h * F
    if k == 0: return Z0, Z0, 0, False
    c, th = (Y, 1.0) if k == 1 else (Y + 0.5 * H.h * F, 0.5)
    return (lambda r: (r[0], Z0, r[1], r[2]))(giai_an(H, t + H.h, c, th, Z0, cach, nk))


def nhay_nghiem(H, t, Y, Z0, Z):
    """Nghiệm Z của phương trình ẩn nằm quá xa giá trị dự báo -> nghi nhảy sang nghiệm khác."""
    thang = np.max(np.abs(Z0 - Y)) + H.h * np.max(np.abs(H.F(t + H.h, Z0))) + 1e-10 * (1 + np.max(np.abs(Y)))
    return np.max(np.abs(Z - Z0)) > 10 * thang


def tich_phan(H, N, cach):
    """Chạy cả 3 công thức N bước với bước H.h."""
    t = H.t0 + H.h * np.arange(N + 1)
    Y = np.full((3, N + 1, H.m), np.nan)
    Y[:, 0] = H.Y0
    tk = SimpleNamespace(vong=[0, 0, 0], du_phong=0, tran=[None] * 3, nhay=[0] * 3, nhay_dau=[None] * 3)
    for k in range(3):
        for n in range(N):
            Z, Z0, s, dp = mot_buoc(H, k, t[n], Y[k, n], cach)
            tk.vong[k] += s
            tk.du_phong += dp
            if not np.all(np.isfinite(Z)) or np.max(np.abs(Z)) > 1e100:
                tk.tran[k] = t[n + 1]
                break
            if k and nhay_nghiem(H, t[n], Y[k, n], Z0, Z):
                tk.nhay[k] += 1
                if tk.nhay_dau[k] is None: tk.nhay_dau[k] = t[n]
            Y[k, n + 1] = Z
    return t, Y, tk


# =====================================================================
#                CÁC ĐOẠN TRÌNH BÀY DÙNG CHUNG
# =====================================================================
def so(v):
    """Số trong bảng: 8 chữ số thập phân, số quá nhỏ/lớn viết dạng mũ."""
    if not np.isfinite(v): return "-"
    return f"{v:.8f}" if v == 0 or 1e-4 <= abs(v) < 1e7 else f"{v:.8e}"


def bo(ds):
    return ds[0] if len(ds) == 1 else "(" + "; ".join(ds) + ")"


def ten_chi_so(H, cs):
    """Tên biến kèm chỉ số bước: {'t': 'tₙ', 'x': 'xₙ', ...}."""
    return {v: v + duoi(cs) for v in [H.t] + H.ten}


def thay_so(H, cay, t, Y):
    """Biểu thức sau khi thay số."""
    return viet(cay, {H.t: sg(t), **{v: sg(Y[j]) for j, v in enumerate(H.ten)}}, True)


def de_bai(H):
    d, m = H.d, H.m
    if d["loai"] == "he":
        ds = [f"{H.ten[j]}' = {viet(H.cay[j])}" for j in range(m)]
    else:
        ds = ["y" + "'" * m + " = " + viet(H.cay[-1], dict(v="y'", w="y''"))]
    return ds + [",  ".join(f"{H.hien[j]}({H.t0:g}) = {H.Y0[j]:g}" for j in range(m))
                 + f",   {H.t} ∈ [{H.t0:g}; {H.T:g}],   h = {H.h:g}"]


def dua_ve_he(H):
    """Đổi biến đưa phương trình cấp k về hệ cấp 1."""
    ds = []
    if H.d["loai"] == "cap" and H.m > 1:
        ds.append("Đặt " + ",  ".join(f"{H.ten[j]} = {H.hien[j]}" for j in range(1, H.m))
                  + f". Phương trình cấp {H.m} trở thành hệ {H.m} phương trình cấp 1:")
    elif H.m > 1:
        ds.append("Bài toán đã ở dạng hệ phương trình cấp 1:")
    else:
        ds.append("Bài toán đã ở dạng phương trình cấp 1:")
    for j in range(H.m):
        ds.append(f"   {H.ten[j]}' = {H.fi[j]}({', '.join([H.t] + H.ten)}) = {viet(H.cay[j])},"
                  f"     {H.ten[j]}({H.t0:g}) = {H.Y0[j]:g}")
    return ds


def cong_thuc(H, k):
    """Công thức k viết riêng cho bài này, từng thành phần."""
    a, b = ten_chi_so(H, "n"), ten_chi_so(H, "n+1")
    ds = []
    for j, v in enumerate(H.ten):
        fa, fb = viet(H.cay[j], a), viet(H.cay[j], b)
        ngoac = lambda u: u if isinstance(H.cay[j], ast.Name) else f"[{u}]"
        ds.append(f"{v}ₙ₊₁ = {v}ₙ + " + (f"h·{ngoac(fa)}" if k == 0 else f"h·{ngoac(fb)}" if k == 1
                                         else f"(h/2)·[{fa} + {'(' + fb + ')' if fb[0] == '-' else fb}]"))
    return ds


def cong_thuc_tuyen(H, k):
    """f = a(t)y + b(t): rút yₙ₊₁ từ công thức ẩn."""
    a, b, y = H.dh[0][0], thay_0(H.cay[0], H.ten[0]), H.ten[0]
    s1 = ten_chi_so(H, "n+1")
    B = "" if la(b, 0) else viet(b, s1)
    th = "h" if k == 1 else "(h/2)"
    if la(a):
        c = -a.value * (1 if k == 1 else 0.5)
        mau = f"1 {'+' if c > 0 else '-'} {'' if abs(c) == 1 else sg(abs(c))}h"
    else:
        mau = f"1 - {th}·({viet(a, s1)})"
    tu = f"{y}ₙ" + (f" + (h/2)·[{viet(H.cay[0], ten_chi_so(H, 'n'))}]" if k == 2 else "") + (f" + {th}·[{B}]" if B else "")
    return f"{y}ₙ₊₁ = {tu if tu == y + 'ₙ' else '(' + tu + ')'} / ({mau})"


def dong_jacobi(H):
    if H.m == 1:
        return [f"∂f/∂{H.ten[0]} = {viet(H.dh[0][0])}"]
    return [f"∂{H.fi[i]}/∂{v} = {viet(H.dh[i][j])}" for i in range(H.m) for j, v in enumerate(H.ten)]


def ghep(ds, moi=3):
    """Ghép các công thức ngắn thành hàng cho gọn."""
    if max(map(len, ds)) > 36: return ds
    r = max(map(len, ds)) + 4
    return ["".join(s.ljust(r) for s in ds[i:i + moi]).rstrip() for i in range(0, len(ds), moi)]


def tinh_buoc(H, k, n, Y, cach, day_du=True):
    """Lời giải chi tiết (thay số) bước n -> n+1 của công thức k. Trả về (các dòng, Yₙ₊₁)."""
    t, h, m = H.t0 + n * H.h, H.h, H.m
    t1, c0, c1 = t + h, duoi(n), duoi(n + 1)
    F, nk, ds = H.F(t, Y), [], []
    Z, Z0, s, dp = mot_buoc(H, k, t, Y, cach, nk)
    doi = ", ".join([H.t + c0] + [v + c0 for v in H.ten])

    def tinh_f(ten_f, j, tt, YY):                     # f = [thay số] = kết quả
        bt, kq = thay_so(H, H.cay[j], tt, YY), sg(H.F(tt, YY)[j])
        return f"{ten_f} = " + (kq if bt == kq else f"{bt} = {kq}")

    if k != 1:
        for j in range(m):
            ds.append(tinh_f(f"{H.fi[j]}({doi})", j, t, Y))
    if k == 0:
        for j, v in enumerate(H.ten):
            ds.append(f"{v}{c1} = {v}{c0} + h·{H.fi[j]} = {sg(Y[j])} + {h:g}·{ng(F[j])}"
                      f" = {sg(Z[j])}")
        return ds, Z
    th, thc = (1.0, f"{h:g}") if k == 1 else (0.5, f"{h / 2:g}")
    if H.tuyen:                                       # giải thẳng, không cần lặp
        a, b = H.fa({H.t: t1, H.ten[0]: 0.0})
        tu = Y[0] + th * h * b + (0.5 * h * F[0] if k == 2 else 0)
        ghi = sg(Y[0]) + (f" + {thc}·{ng(F[0])}" if k == 2 else "") + (f" + {thc}·{ng(b)}" if b else "")
        ds.append(f"{H.ten[0]}{c1} = {ghi if ghi[0] != "-" and " " not in ghi else "(" + ghi + ")"} / (1 - {thc}·{ng(a)}) = {sg(tu)}/{sg(1 - th * h * a)} = {sg(Z[0])}")
        return ds, Z
    C = Y if k == 1 else Y + 0.5 * h * F
    if k == 2:
        for j, v in enumerate(H.ten):
            ds.append(f"c{duoi(j + 1) if m > 1 else ''} = {v}{c0} + (h/2)·{H.fi[j]} = {sg(Y[j])} + {thc}·{ng(F[j])} = {sg(C[j])}")
    zt = lambda s_: [v + lap(s_) for v in H.ten]
    ds.append(f"Giá trị đầu (Euler hiện):  {bo(zt(0))} = {bo([sg(v) for v in Z0])}")
    if not nk:
        ds.append("Không giải được phương trình ẩn ở bước này.")
        return ds, Z
    Z_, G, A, dZ, moi = nk[0]
    if G is None:                                     # lặp đơn
        for j in range(m):
            ds.append(f"{H.ten[j]}{lap(1)} = {sg(C[j])} + {thc}·[{thay_so(H, H.cay[j], t1, Z_)}] = {sg(moi[j])}")
    elif m == 1:
        J = H.J(t1, Z_)[0, 0]
        ds.append(f"g({H.ten[0]}{lap(0)}) = {sg(Z_[0])} - {ng(C[0])} - {thc}·[{thay_so(H, H.cay[0], t1, Z_)}] = {sg(G[0])}")
        ds.append(f"∂f/∂{H.ten[0]} = {thay_so(H, H.dh[0][0], t1, Z_)} = {sg(J)}")
        ds.append(f"g'({H.ten[0]}{lap(0)}) = 1 - {thc}·{ng(J)} = {sg(A[0, 0])}")
        ds.append(f"{H.ten[0]}{lap(1)} = {sg(Z_[0])} - {ng(G[0])}/{ng(A[0, 0])} = {sg(moi[0])}")
    else:
        for j in range(m):
            ds.append(f"G{duoi(j + 1)} = {sg(Z_[j])} - {ng(C[j])} - {thc}·[{thay_so(H, H.cay[j], t1, Z_)}] = {sg(G[j])}")
        J = H.J(t1, Z_)
        o = lambda M: [[sg(v) for v in r] for r in M]
        r = max(len(s_) for M in (J, A) for hang in o(M) for s_ in hang)
        for i in range(m):
            dau = ("J = ", "  I - " + thc + "·J = ") if i == 0 else ("    ", " " * (len(thc) + 11))
            ds.append(dau[0] + "[ " + "  ".join(s_.rjust(r) for s_ in o(J)[i]) + " ]" + dau[1]
                      + "[ " + "  ".join(s_.rjust(r) for s_ in o(A)[i]) + " ]")
        ds.append(f"Giải hệ (I - {thc}·J)·Δ = G:   Δ = {bo([sg(v) for v in dZ])}")
        ds.append(f"{bo(zt(1))} = {bo(zt(0))} - Δ = {bo([sg(v) for v in moi])}")
    if day_du:
        for i, r in enumerate(nk[1:6], 2):
            ds.append(f"{bo(zt(i))} = {bo([sg(v, 8) for v in r[4]])}")
        if len(nk) > 6: ds.append("...")
    if dp: ds.append("(Lặp đơn không hội tụ ở bước này nên chuyển sang Newton.)")
    ds.append(f"Dừng sau {s} vòng lặp:  {bo([v + c1 for v in H.ten])} = {bo([sg(v) for v in Z])}")
    return ds, Z


def bang(H, t, Y, j, chi_so):
    """Bảng giá trị thành phần j của ba công thức."""
    ex = H.yex is not None and j == 0
    hd = f"{'n':>6} {H.t + 'ₙ':>9} {'Euler hiện':>17} {'Euler ẩn':>17} {'Hình thang':>17}"
    if ex: hd += f" {'Nghiệm đúng':>17} {'|ε| EH':>10} {'|ε| EA':>10} {'|ε| HT':>10}"
    ds = [hd, "-" * len(hd)]
    truoc = 0
    for n in chi_so:
        if n - truoc > 1 and truoc and truoc + 1 not in chi_so and truoc - 1 in chi_so:
            ds.append(f"{'...':>6}")
        truoc = n
        s = f"{n:>6} {t[n]:>9.6g}" + "".join(f" {so(Y[k, n, j]):>17}" for k in range(3))
        if ex:
            e = H.yex(t[n])
            s += f" {so(e):>17}" + "".join(f" {abs(Y[k, n, j] - e):>10.2e}" for k in range(3))
        ds.append(s)
    return ds


def so_phuc(z):
    return sg(z.real) if abs(z.imag) < 1e-12 else f"{sg(z.real)} ± {sg(abs(z.imag))}i"


def on_dinh(H, t, Y):
    """Các dòng xét ổn định tại (t0, Y0) và dọc theo nghiệm hình thang đã tính."""
    ds = []
    if H.m == 1:
        lam = np.array([complex(H.J(H.t0, H.Y0)[0, 0])])
        ds.append(f"λ = ∂f/∂{H.ten[0]} = {viet(H.dh[0][0])};  tại ({H.t}₀; {H.ten[0]}₀) = ({H.t0:g}; {H.Y0[0]:g}):")
    else:
        lam = np.linalg.eigvals(H.J(H.t0, H.Y0)).astype(complex)
        ds.append(f"λ là trị riêng của ma trận Jacobi J tại ({H.t}₀, Y₀):")
    for l in lam:
        if l.imag < -1e-12: continue                  # liên hợp của trị riêng đã xét
        z = H.h * l
        if l.real >= -1e-14:
            ds.append(f"   λ = {so_phuc(l)}: Re λ ≥ 0, không xét ổn định tuyệt đối (nghiệm đúng cũng không tắt dần)")
            continue
        q = abs(1 + z)
        ds.append(f"   λ = {so_phuc(l)},  z = hλ = {so_phuc(z)}:")
        ds.append(f"      Euler hiện: |1 + z| = {q:.4f} {'<' if q < 1 else '≥'} 1 → {'ổn định' if q < 1 else 'KHÔNG ổn định'}"
                  f"  (cần h < {sg(-2 * l.real / abs(l) ** 2, 4)})")
        ds.append(f"      Euler ẩn: |1/(1 - z)| = {1 / abs(1 - z):.4f} < 1 → ổn định;"
                  f"   hình thang: |(1 + z/2)/(1 - z/2)| = {abs((1 + z / 2) / (1 - z / 2)):.4f} < 1 → ổn định")
    L, hong, dem = 0.0, None, 0                                   # hong = (cận của h nhỏ nhất, thời điểm)
    if not (H.tuyen and not co_bien(H.dh[0][0], H.t)):            # J không phải hằng số: xét dọc nghiệm
        for n in np.unique(np.linspace(0, len(t) - 1, 400).astype(int)):
            if not np.all(np.isfinite(Y[2, n])): break
            J = H.J(t[n], Y[2, n])
            if not np.all(np.isfinite(J)): break
            L = max(L, np.abs(J).sum(axis=1).max())
            e = np.linalg.eigvals(J)
            e = e[e.real < -1e-9]
            dem += 1
            if len(e):
                can = np.min(-2 * e.real / np.abs(e) ** 2)
                if can <= H.h and (hong is None or can < hong[0]): hong = (can, t[n])
        ds.append(f"J thay đổi theo nghiệm nên kiểm tra thêm tại {dem} điểm dọc theo nghiệm (hình thang): " +
                  (f"có điểm |1 + hλ| ≥ 1 (ngặt nhất tại {H.t} ≈ {hong[1]:g}, ở đó cần h < {sg(hong[0], 4)}) nên Euler hiện có thể mất ổn định cục bộ."
                   if hong is not None else "không có điểm nào Euler hiện vi phạm |1 + hλ| < 1 (với Re λ < 0)."))
    else:
        L = abs(lam[0])
    return ds, L, hong


def cap_hoi_tu(H, cach, muc=6):
    """Giải lại với h, h/2, h/4, ... trên [t0, t*]. Trả về t*, bảng số (3 x ...), cấp p."""
    ns = max(1, min(H.N, int(round(1.0 / H.h))))
    kq = []
    for r in range(muc):
        H2 = SimpleNamespace(**{**vars(H), "h": H.h / 2 ** r})
        kq.append(tich_phan(H2, ns * 2 ** r, cach)[1][:, -1, 0])
    ts = H.t0 + ns * H.h
    A = np.array(kq).T
    E = np.abs(A - H.yex(ts)) if H.yex else np.abs(A[:, :-1] - A[:, 1:])
    nho = 1e-11 * (1 + np.nanmax(np.abs(A))) if np.any(np.isfinite(A)) else 0
    p = [np.log2(e[-2] / e[-1]) if np.isfinite(e[-1]) and e[-1] > nho else None for e in E]
    return ts, E, p


def tham_chieu(H, t):
    """Nghiệm đúng (nếu đề cho) hoặc nghiệm tham chiếu của scipy tại mọi điểm lưới."""
    if H.yex: return np.array([[H.yex(v)] for v in t]), "nghiệm đúng"
    try:
        from scipy.integrate import solve_ivp
        s = solve_ivp(H.F, (H.t0, H.T), H.Y0, method="DOP853", rtol=1e-12, atol=1e-13, dense_output=True)
        if s.success and np.all(np.isfinite(s.y)): return s.sol(t).T, "nghiệm tham chiếu"
    except ImportError:
        return None, "thiếu scipy"
    except Exception:
        pass
    return None, "không tính được"


# =====================================================================
#                    BÀI LÀM GỌN ĐỂ CHÉP
# =====================================================================
def nhan_xet(H, tk, lech, nguon):
    ds = []
    for k in range(3):
        if tk.tran[k] is not None:
            ds.append(f"{PP[k]} dừng tại {H.t} ≈ {tk.tran[k]:g} (số quá lớn" + (" hoặc phương trình ẩn không giải được" if k else "")
                      + "): bước h này quá lớn đối với công thức.")
        if tk.nhay[k]:
            ds.append(f"{PP[k]}: từ {H.t} = {tk.nhay_dau[k]:g} có {tk.nhay[k]} bước mà nghiệm của phương trình ẩn nằm rất xa"
                      " giá trị dự báo (có thể đã nhảy sang nghiệm khác), kết quả từ đó không đáng tin.")
    xau = [k for k in range(3) if lech[k] is not None]
    if xau:
        ds.append(f"So với {nguon}, sai số |εₙ| vượt mức 0.05·max(1, |giá trị đúng|) lần đầu tại: "
                  + ";  ".join(f"{PP[k]} {H.t} ≈ {lech[k]:g}" for k in xau) + ".")
        ds.append(f"Với h = {H.h:g} kết quả trên các đoạn đó chưa đáng tin; muốn chính xác hơn phải giảm h.")
    elif nguon == "không tính được":
        ds.append("Không tính được nghiệm tham chiếu đến T: nghiệm đúng có thể tăng vô hạn hoặc không xác định trước T,"
                  " khi đó các giá trị sau thời điểm ấy không có ý nghĩa. Cần kiểm tra lại đề.")
    elif nguon in ("nghiệm đúng", "nghiệm tham chiếu"):
        ds.append(f"Cả ba công thức đều bám sát {nguon} trên toàn đoạn: |εₙ| ≤ 0.05·max(1, |giá trị đúng|).")
    return ds


def bai_lam(H, R):
    D, m, t = [], H.m, H.t
    v = lambda s="": D.append(s)
    khoi = lambda ds, le=6: D.extend(" " * le + s for s in ds)
    yn = lambda n: f"{H.V}{duoi(n)}"
    v("Bài làm")
    v()
    v("1. Đưa về bài toán Cauchy")
    if H.d.get("ghi_chu"): v("   " + H.d["ghi_chu"])
    khoi(dua_ve_he(H), 3)
    if m > 1:
        v(f"   Viết gọn:  Y' = F({t}, Y),  Y({H.t0:g}) = Y₀,  với Y = ({'; '.join(H.ten)}),  F = ({'; '.join(H.fi)}),"
          f"  Y₀ = {bo([f'{c:g}' for c in H.Y0])}.")
    v()
    v("2. Lưới")
    v(f"   N = (T - {t}₀)/h = ({H.T:g} - {sg(H.t0)})/{H.h:g} = {H.N};    {t}ₙ = {t}₀ + nh = "
      + (f"{H.t0:g} + " if H.t0 else "") + f"{H.h:g}n,   n = 0, 1, ..., {H.N}.")
    v(f"   Kí hiệu {H.V}ₙ là giá trị gần đúng của {H.V}({t}ₙ).")
    v()
    v("3. Các công thức")
    v(f"   Tích phân hai vế trên [{t}ₙ; {t}ₙ₊₁]:   {H.V}({t}ₙ₊₁) = {H.V}({t}ₙ) + ∫ {H.Fv}(s, {H.V}(s)) ds.")
    v("   Thay tích phân bằng diện tích hình chữ nhật trái, hình chữ nhật phải, hình thang, ta được:")
    ten_ct = [f"{H.V}ₙ₊₁ = {H.V}ₙ + h·{H.Fv}({t}ₙ, {H.V}ₙ)", f"{H.V}ₙ₊₁ = {H.V}ₙ + h·{H.Fv}({t}ₙ₊₁, {H.V}ₙ₊₁)",
              f"{H.V}ₙ₊₁ = {H.V}ₙ + (h/2)·[{H.Fv}({t}ₙ, {H.V}ₙ) + {H.Fv}({t}ₙ₊₁, {H.V}ₙ₊₁)]"]
    for k in range(3):
        v(f"   {'abc'[k]}) {PP[k]}:  {ten_ct[k]}")
        khoi(cong_thuc(H, k), 9)
        if k and H.tuyen: v("         Suy ra:  " + cong_thuc_tuyen(H, k))
    if not H.tuyen:
        v("   Hai công thức sau là phương trình ẩn, viết chung:  "
          f"{H.V}ₙ₊₁ = c + θh·{H.Fv}({t}ₙ₊₁, {H.V}ₙ₊₁),  trong đó")
        v(f"      Euler ẩn: θ = 1, c = {H.V}ₙ;     hình thang: θ = 1/2, c = {H.V}ₙ + (h/2)·{H.Fv}({t}ₙ, {H.V}ₙ).")
        v(f"   Giá trị đầu lấy theo Euler hiện:  {H.V}⁽⁰⁾ = {H.V}ₙ + h·{H.Fv}({t}ₙ, {H.V}ₙ).")
        if R.cach == "lap":
            v(f"   Giải bằng lặp đơn:  {H.V}⁽ˢ⁺¹⁾ = c + θh·{H.Fv}({t}ₙ₊₁, {H.V}⁽ˢ⁾)   (hội tụ nếu θhL < 1).")
        elif m == 1:
            y = H.V
            v(f"   Giải bằng Newton:  g({y}) = {y} - c - θh·f({t}ₙ₊₁, {y}) = 0,   g'({y}) = 1 - θh·∂f/∂{y},")
            v(f"                      {y}⁽ˢ⁺¹⁾ = {y}⁽ˢ⁾ - g({y}⁽ˢ⁾)/g'({y}⁽ˢ⁾)")
            khoi(["với  " + dong_jacobi(H)[0]])
        else:
            v(f"   Giải bằng Newton:  G(Y) = Y - c - θh·F({t}ₙ₊₁, Y) = 0;")
            v("                      giải hệ (I - θh·J)·Δ = G(Y⁽ˢ⁾) rồi đặt Y⁽ˢ⁺¹⁾ = Y⁽ˢ⁾ - Δ,")
            v("   trong đó J là ma trận Jacobi của F theo Y, gồm các phần tử:")
            khoi(ghep(dong_jacobi(H)))
    v()
    v("4. Tính toán")
    Ys = [H.Y0] * 3
    for n in range(min(2, H.N)):
        v(f"   * Bước n = {n}:  từ {t}{duoi(n)} = {sg(H.t0 + n * H.h)} đến {t}{duoi(n + 1)} = {sg(H.t0 + (n + 1) * H.h)}")
        for k in range(3):
            ds, Z = tinh_buoc(H, k, n, Ys[k], R.cach, day_du=False)
            if n and k and not H.tuyen:
                ds = [f"Tương tự, {bo([w + duoi(n + 1) for w in H.ten])} = {bo([sg(c) for c in Z])}"]
            v(f"     {PP[k]}:")
            khoi(ds, 9)
            Ys[k] = Z
    v("   * Tiếp tục như trên, ta được bảng:")
    chi = sorted(set([i for i in range(4) if i <= H.N] + [int(round(H.N * i / 1000)) for i in (5, 10, 25, 50, 125)]
                     + [int(round(H.N * i / 4)) for i in range(1, 5)]))
    for j in range(m):
        v()
        if m > 1: v(f"   Thành phần {H.ten[j]}" + (f" = {H.hien[j]}" if H.hien[j] != H.ten[j] else "") + ":")
        khoi(bang(H, R.t, R.Y, j, chi), 2)
    v()
    v("5. Ổn định tuyệt đối")
    v("   Phương trình thử y' = λy, Re λ < 0; đặt z = hλ. Miền ổn định tuyệt đối:")
    v("      Euler hiện: |1 + z| < 1;     Euler ẩn: |1 - z| > 1;     hình thang: Re z < 0.")
    khoi(R.od, 3)
    v()
    v("6. Sai số và nhận xét")
    v(f"   Đặt εₙ = {H.V}({t}ₙ) - {H.V}ₙ. Nếu {H.Fv} liên tục, có đạo hàm liên tục và Lipschitz theo {H.V} với hằng số L thì")
    v(f"      Euler hiện:  |εₙ| ≤ e^(L({t}ₙ - {t}₀))·(|ε₀| + M·h),  ở đây ε₀ = 0  ⇒  hội tụ cấp 1.")
    v("   Euler ẩn cũng hội tụ cấp 1, hình thang hội tụ cấp 2.")
    if any(q is not None for q in R.p):
        v(f"   Tính thử với h, h/2, ..., h/32 tại {t} = {R.ts:g} được cấp hội tụ:  "
          + ";  ".join(f"{PP[k]} p ≈ {R.p[k]:.2f}" if R.p[k] is not None else f"{PP[k]}: không xác định" for k in range(3)) + ".")
    if R.p_la: v("   " + R.p_la)
    khoi(R.nx, 3)
    v()
    v("7. Kết luận")
    v(f"   Tại {t} = {H.T:g}:")
    for k in range(3):
        w = R.Y[k, -1]
        v(f"      {PP[k]:<11}: " + (";  ".join(f"{H.hien[j]}({H.T:g}) ≈ {sg(w[j])}" for j in range(m))
                                 if np.all(np.isfinite(w)) else "không tính được đến T với bước h này")
          + (f"    (sai số ≈ {sg(R.sai[k], 3)})" if R.sai[k] is not None and np.isfinite(R.sai[k]) else ""))
    if any(q is not None for q in R.sai):
        v(f"   Sai số là max|εₙ| của các thành phần tại {t} = {H.T:g}, so với {R.nguon}.")
    return D


# =====================================================================
#                       LỜI GIẢI ĐẦY ĐỦ
# =====================================================================
def giai(ten_bai, d, cach="newton"):
    H = lap_bai(d)
    ten_bai = re.sub(r"[^\w-]", "_", ten_bai)
    m, t, V, Fv = H.m, H.t, H.V, H.Fv
    dong = []

    def out(s=""):
        print(s)
        dong.append(s)

    def chu_thich(khoi):
        if CO_CHU_THICH:
            for s in khoi.strip("\n").split("\n"):
                out(("  | " + s).rstrip())
            out()

    if not np.all(np.isfinite(H.F(H.t0, H.Y0))):
        raise ValueError(f"Vế phải không xác định tại ({t}0, {V}0), kiểm tra lại đề.")
    out("=" * 90)
    out(f"BÀI {ten_bai}.  GIẢI BÀI TOÁN CAUCHY BẰNG EULER HIỆN, EULER ẨN VÀ HÌNH THANG")
    out("=" * 90)
    for s in de_bai(H):
        out("   " + s)
    if H.yex: out(f"   Nghiệm đúng (để so sánh): {H.ten[0]}({t}) = {viet(H.cx)}")
    if d.get("ghi_chu"): out("   " + d["ghi_chu"])

    # ---- 1
    out("\nBƯỚC 1. ĐƯA VỀ BÀI TOÁN CAUCHY CHO HỆ CẤP 1")
    chu_thich(f"""
DẠNG CHUẨN (slide 2)
  {V}' = {Fv}({t}, {V}),  {t} ∈ [{t}₀; T],     {V}({t}₀) = {V}₀
KÍ HIỆU
  {t}  : biến độc lập;     {V}({t}) : hàm cần tìm{" (véctơ gồm các ẩn " + ", ".join(H.ten) + ")" if m > 1 else ""}
  {Fv}  : vế phải{" (véctơ gồm " + ", ".join(H.fi) + ")" if m > 1 else ""};     {V}₀ : giá trị ban đầu
ĐIỀU KIỆN để bài toán có nghiệm duy nhất
  {Fv} liên tục theo {t} và Lipschitz theo {V}:  |{Fv}({t}, u) - {Fv}({t}, w)| ≤ L·|u - w|""" + (f"""
CÁCH ĐƯA PHƯƠNG TRÌNH CẤP {m} VỀ HỆ
  Đặt mỗi đạo hàm cấp thấp hơn {m} là một ẩn mới; phương trình cuối của hệ chính là đề bài.""" if d["loai"] == "cap" and m > 1 else ""))
    for s in dua_ve_he(H):
        out("  " + s)
    if m > 1:
        out(f"  Viết gọn:  Y' = F({t}, Y),   Y = ({'; '.join(H.ten)}),   Y₀ = {bo([f'{c:g}' for c in H.Y0])}")

    # ---- 2
    out("\nBƯỚC 2. LƯỚI")
    chu_thich(f"""
KÍ HIỆU
  h : bước lưới;    N : số bước;    {t}ₙ : nút lưới thứ n
  {V}ₙ : giá trị gần đúng của {V}({t}ₙ);     {Fv}ₙ = {Fv}({t}ₙ, {V}ₙ)""")
    out(f"  N = (T - {t}₀)/h = ({H.T:g} - {sg(H.t0)})/{H.h:g} = {H.N}")
    out(f"  {t}ₙ = {t}₀ + n·h = {H.t0:g} + {H.h:g}n,   n = 0, 1, ..., {H.N}")

    # ---- 3
    out("\nBƯỚC 3. XÂY DỰNG CÔNG THỨC")
    chu_thich(f"""
PHƯƠNG TRÌNH TÍCH PHÂN (slide 3): lấy tích phân hai vế trên [{t}ₙ; {t}ₙ₊₁]
  {V}({t}ₙ₊₁) = {V}({t}ₙ) + ∫ {Fv}(s, {V}(s)) ds      (cận từ {t}ₙ đến {t}ₙ₊₁)
Ý NGHĨA HÌNH HỌC (slide 4): tích phân là diện tích dưới đường cong {V}', thay gần đúng bằng
  hình chữ nhật, chiều cao lấy ở đầu trái  : h·{Fv}({t}ₙ, {V}ₙ)                          → Euler hiện
  hình chữ nhật, chiều cao lấy ở đầu phải  : h·{Fv}({t}ₙ₊₁, {V}ₙ₊₁)                      → Euler ẩn
  hình thang                               : (h/2)·[{Fv}({t}ₙ, {V}ₙ) + {Fv}({t}ₙ₊₁, {V}ₙ₊₁)]   → hình thang""")
    out(f"  (1) Euler hiện:   {V}ₙ₊₁ = {V}ₙ + h·{Fv}({t}ₙ, {V}ₙ)")
    out(f"  (2) Euler ẩn:     {V}ₙ₊₁ = {V}ₙ + h·{Fv}({t}ₙ₊₁, {V}ₙ₊₁)")
    out(f"  (3) Hình thang:   {V}ₙ₊₁ = {V}ₙ + (h/2)·[{Fv}({t}ₙ, {V}ₙ) + {Fv}({t}ₙ₊₁, {V}ₙ₊₁)]")
    out("\n  Áp dụng cho bài này:")
    for k in range(3):
        out(f"  ({k + 1}) {PP[k]}:")
        for s in cong_thuc(H, k):
            out("        " + s)
        if k and H.tuyen: out("        suy ra  " + cong_thuc_tuyen(H, k))
    out()
    if H.tuyen:
        chu_thich(f"""
GIẢI PHƯƠNG TRÌNH ẨN
  Ở (2), (3) ẩn {V}ₙ₊₁ có mặt ở cả hai vế. Bài này {Fv} là hàm bậc nhất theo {V} nên chỉ cần
  chuyển các số hạng chứa {V}ₙ₊₁ sang một vế rồi chia, không cần lặp.""")
    else:
        chu_thich(f"""
GIẢI PHƯƠNG TRÌNH ẨN
  Ở (2), (3) ẩn {V}ₙ₊₁ có mặt ở cả hai vế. Viết chung:   {V}ₙ₊₁ = c + θh·{Fv}({t}ₙ₊₁, {V}ₙ₊₁)
     Euler ẩn  : θ = 1,     c = {V}ₙ
     Hình thang: θ = 1/2,   c = {V}ₙ + (h/2)·{Fv}({t}ₙ, {V}ₙ)
  Kí hiệu {V}⁽ˢ⁾ là giá trị gần đúng của {V}ₙ₊₁ ở vòng lặp thứ s.
  Giá trị đầu (lấy theo Euler hiện):   {V}⁽⁰⁾ = {V}ₙ + h·{Fv}({t}ₙ, {V}ₙ)
""" + (f"""PHƯƠNG PHÁP LẶP ĐƠN
  {V}⁽ˢ⁺¹⁾ = c + θh·{Fv}({t}ₙ₊₁, {V}⁽ˢ⁾),     hội tụ khi θhL < 1""" if cach == "lap" else f"""PHƯƠNG PHÁP NEWTON
  g({V}) = {V} - c - θh·f({t}ₙ₊₁, {V}) = 0,      g'({V}) = 1 - θh·∂f/∂{V}
  {V}⁽ˢ⁺¹⁾ = {V}⁽ˢ⁾ - g({V}⁽ˢ⁾)/g'({V}⁽ˢ⁾)""" if m == 1 else f"""PHƯƠNG PHÁP NEWTON CHO HỆ
  G(Y) = Y - c - θh·F({t}ₙ₊₁, Y) = 0
  Mỗi vòng lặp: giải hệ tuyến tính (I - θh·J)·Δ = G(Y⁽ˢ⁾), rồi Y⁽ˢ⁺¹⁾ = Y⁽ˢ⁾ - Δ
  I : ma trận đơn vị;    J : ma trận Jacobi, phần tử hàng i cột j là đạo hàm riêng của fᵢ theo ẩn thứ j""") + f"""
DỪNG khi  max|{V}⁽ˢ⁺¹⁾ - {V}⁽ˢ⁾| ≤ {TOL:g}·(1 + max|{V}⁽ˢ⁺¹⁾|)""")
    out("  Đạo hàm riêng của vế phải (dùng cho " + ("Newton và " if not H.tuyen and cach != "lap" else "") + "xét ổn định):")
    for s in ghep(dong_jacobi(H)):
        out("        " + s)

    # ---- tính
    T_, Y, tk = tich_phan(H, H.N, cach)
    od, L, _ = on_dinh(H, T_, Y)
    ref, nguon = tham_chieu(H, T_)
    lech = [None] * 3
    if ref is not None:
        for k in range(3):
            hong = np.abs(Y[k, :, :ref.shape[1]] - ref) > 0.05 * np.maximum(1.0, np.abs(ref))
            hang = np.where((hong | ~np.isfinite(Y[k, :, :ref.shape[1]])).any(axis=1))[0]
            if len(hang): lech[k] = T_[hang[0]]
    sai = [None if ref is None else float(np.max(np.abs(Y[k, -1, :ref.shape[1]] - ref[-1]))) for k in range(3)]
    ts, E, p = cap_hoi_tu(H, cach)
    nx = nhan_xet(H, tk, lech, nguon)
    la_k = [PP[k] for k in range(3) if p[k] is not None and abs(p[k] - (1, 1, 2)[k]) > 0.3]
    p_la = (f"p của {', '.join(la_k)} khác lý thuyết: h còn quá lớn hoặc nghiệm không đủ trơn trên [{t}₀; {ts:g}]"
            " nên phép thử này chưa dùng để kết luận được.") if la_k else ""

    # ---- 4
    out("\nBƯỚC 4. MIỀN ỔN ĐỊNH TUYỆT ĐỐI")
    chu_thich("""
PHƯƠNG TRÌNH THỬ (slide 11):  y' = λy, Re λ < 0. Nghiệm đúng y(t) = e^(λt)·y₀ → 0 khi t → ∞.
  Miền ổn định tuyệt đối: tập các z = hλ mà nghiệm số yₙ → 0 khi n → ∞.
THAY VÀO TỪNG CÔNG THỨC
  Euler hiện : yₙ₊₁ = yₙ + hλyₙ = (1 + z)·yₙ                 → |1 + z| < 1  (hình tròn tâm -1, bán kính 1)
  Euler ẩn   : yₙ₊₁ = yₙ + hλyₙ₊₁  ⇒  yₙ₊₁ = yₙ/(1 - z)      → |1 - z| > 1  (chứa cả nửa mặt phẳng Re z < 0)
  Hình thang : yₙ₊₁ = [(1 + z/2)/(1 - z/2)]·yₙ               → Re z < 0
  ⇒ Euler hiện phải chọn h đủ nhỏ: h < -2·Re λ/|λ|²; hai công thức ẩn ổn định với mọi h > 0.
ÁP DỤNG cho bài tổng quát: λ là """ + (f"∂f/∂{V}" if m == 1 else "các trị riêng của ma trận Jacobi J")
               + ("" if H.tuyen and not co_bien(H.dh[0][0], t) else " (thay đổi theo nghiệm nên chỉ là đánh giá cục bộ)"))
    for s in od:
        out("  " + s)
    if L and not H.tuyen and cach == "lap":
        out(f"  Ước lượng hằng số Lipschitz dọc nghiệm: L ≈ {sg(L, 4)};  lặp đơn: hL ≈ {sg(H.h * L, 4)} (Euler ẩn),"
            f" hL/2 ≈ {sg(H.h * L / 2, 4)} (hình thang), cần nhỏ hơn 1.")

    # ---- 5
    sb = min(SO_BUOC_CHI_TIET, H.N)
    out(f"\nBƯỚC 5. TÍNH CHI TIẾT {sb} BƯỚC ĐẦU (số viết ra làm tròn 6 chữ số, máy tính giữ đủ chữ số)")
    Ys = [H.Y0] * 3
    for n in range(sb):
        out(f"\n  ----- n = {n}:   {t}{duoi(n)} = {sg(H.t0 + n * H.h)}  →  {t}{duoi(n + 1)} = {sg(H.t0 + (n + 1) * H.h)} -----")
        for k in range(3):
            out(f"  ({k + 1}) {PP[k]}, từ {bo([v + duoi(n) for v in H.ten])} = {bo([sg(c) for c in Ys[k]])}:")
            ds, Ys[k] = tinh_buoc(H, k, n, Ys[k], cach)
            for s in ds:
                out("        " + s)

    # ---- 6
    bi = max(1, H.N // SO_DONG_BANG)
    chi = sorted(set(range(0, H.N + 1, bi)) | {H.N})
    out(f"\nBƯỚC 6. BẢNG KẾT QUẢ (in cách {bi} bước; đủ {H.N + 1} điểm trong file CSV)")
    for j in range(m):
        out(f"\n  Thành phần {H.ten[j]}" + (f" = {H.hien[j]}" if H.hien[j] != H.ten[j] else "") + ":")
        for s in bang(H, T_, Y, j, chi):
            out("  " + s)
    if not H.tuyen:
        out(f"\n  Số vòng lặp trung bình mỗi bước: Euler ẩn {tk.vong[1] / H.N:.2f};  hình thang {tk.vong[2] / H.N:.2f}"
            + (f";  {tk.du_phong} bước phải chuyển từ lặp đơn sang Newton" if tk.du_phong else ""))

    # ---- 7
    out("\nBƯỚC 7. SAI SỐ VÀ CẤP HỘI TỤ")
    chu_thich(f"""
KÍ HIỆU (slide 7, 8)
  εₙ = {V}({t}ₙ) - {V}ₙ : sai số tại {t}ₙ;     L : hằng số Lipschitz của {Fv} theo {V}
  Phương pháp hội tụ nếu |εₙ| → 0 khi h → 0; hội tụ cấp p nếu |εₙ|/hᵖ → hằng số khi h → 0.
SAI SỐ CỦA EULER HIỆN (slide 8 - 10)
  εₙ₊₁ = εₙ + I₁ + I₂      (các tích phân lấy từ {t}ₙ đến {t}ₙ₊₁)
     I₁ = ∫[{Fv}(s, {V}(s)) - {Fv}(s, {V}ₙ)]ds,     |I₁| ≤ Lh|εₙ| + LC₁h² + LC₂h³
     I₂ = ∫[{Fv}(s, {V}ₙ) - {Fv}({t}ₙ, {V}ₙ)]ds,      |I₂| ≤ C₃h²
  ⇒ |εₙ₊₁| ≤ (1 + Lh)|εₙ| + Ch²
           ≤ (1 + Lh)ⁿ⁺¹|ε₀| + Ch²·[(1 + Lh)ⁿ⁺¹ - 1]/(Lh)
           ≤ e^(L({t}ₙ₊₁ - {t}₀))·|ε₀| + M·e^(L({t}ₙ₊₁ - {t}₀))·h,     M = C/L
  Ở đây ε₀ = 0 (giá trị đầu cho đúng) nên |εₙ| = O(h): Euler hiện hội tụ cấp 1.
HAI CÔNG THỨC CÒN LẠI
  Euler ẩn: sai số mỗi bước O(h²) → cấp 1.    Hình thang: sai số mỗi bước O(h³) → cấp 2.
KIỂM TRA BẰNG SỐ: giải lại với h, h/2, h/4, ..., h/32 trên [{t}₀; {t}*]
  """ + ("p = log₂( |ε(h/16)| / |ε(h/32)| )" if H.yex else
         "Δ(h) = |y_h({0}*) - y_(h/2)({0}*)| dùng thay cho sai số;   p = log₂( Δ(h/8) / Δ(h/16) )".format(t)))
    nhan_h = ["h"] + [f"h/{2 ** r}" for r in range(1, 6)]
    out(f"  {t}* = {ts:g},  thành phần {H.ten[0]},  bảng " + ("|ε|:" if H.yex else "Δ:"))
    hd = f"  {'Công thức':<12}" + "".join(f" {s:>10}" for s in nhan_h[:E.shape[1]]) + f" {'p':>8} {'lý thuyết':>10}"
    out(hd)
    out("  " + "-" * (len(hd) - 2))
    for k in range(3):
        out(f"  {PP[k]:<12}" + "".join(f" {v:>10.3e}" for v in E[k]) + f" {'-' if p[k] is None else f'{p[k]:.3f}':>8} {(1, 1, 2)[k]:>10}")
    if any(q is None for q in p):
        out("  (Dấu -: sai số đã ở mức làm tròn của máy hoặc không tính được nên không xác định p.)")
    if p_la: out("  Chú ý: " + p_la)
    if ref is not None:
        out(f"\n  So với {nguon}" + (" (scipy, DOP853, sai số tương đối 1e-12)" if not H.yex else "") + f" tại cả {H.N + 1} nút:")
        hd = f"  {'Thành phần':<11}" + "".join(f" {'max|ε| ' + s:>14}" for s in KH) + f" {f'giá trị tại {t} = {H.T:g}':>24}"
        out(hd)
        out("  " + "-" * (len(hd) - 2))
        for j in range(ref.shape[1]):
            out(f"  {H.ten[j]:<11}" + "".join(f" {np.nanmax(np.abs(Y[k, :, j] - ref[:, j])):>14.3e}" for k in range(3))
                + f" {so(ref[-1, j]):>24}")
    else:
        out(f"\n  Không so sánh được với nghiệm tham chiếu ({nguon}).")
    out("\n  NHẬN XÉT")
    for s in ["Euler hiện: tính thẳng, đơn giản nhất nhưng h bị ràng buộc bởi điều kiện ổn định.",
              "Euler ẩn: cùng cấp 1, ổn định với mọi h khi Re λ < 0, đổi lại phải giải phương trình ẩn.",
              "Hình thang: cấp 2 nên thường chính xác hơn hẳn khi h đủ nhỏ, cũng phải giải phương trình ẩn."] + nx:
        out("   - " + s)

    # ---- lưu
    with open(f"ket_qua_{ten_bai}.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(dong) + "\n")
    with open(f"ket_qua_{ten_bai}.csv", "w", encoding="utf-8") as f:
        f.write(f"n,{t}," + ",".join(f"{H.ten[j]}_{KH[k]}" for j in range(m) for k in range(3)) + "\n")
        for n in range(H.N + 1):
            f.write(f"{n},{T_[n]:.10g}," + ",".join(f"{Y[k, n, j]:.12g}" for j in range(m) for k in range(3)) + "\n")
    R = SimpleNamespace(t=T_, Y=Y, cach=cach, od=od, ts=ts, p=p, nx=nx, lech=lech, p_la=p_la, sai=sai, nguon=nguon)
    BL = bai_lam(H, R)
    print("\n" + "#" * 90)
    print("#  BÀI LÀM ĐỂ CHÉP  (bản gọn, số liệu lấy từ kết quả ở trên)")
    print("#" * 90 + "\n")
    print("\n".join(BL))
    print("\n" + "-" * 90)
    print("SOÁT LẠI TRƯỚC KHI NỘP (không chép phần này)")
    print("  [ ] Vế phải, giá trị ban đầu, đoạn tính và h đúng với đề")
    if d["loai"] == "cap" and m > 1: print("  [ ] Đã ghi phép đặt ẩn phụ và đủ điều kiện ban đầu cho từng ẩn")
    print("  [ ] Euler ẩn, hình thang: vế phải dùng " + f"{t}(n+1), không phải {t}(n); hình thang có hệ số h/2")
    print("  [ ] Máy tính cầm tay để ở chế độ RADIAN nếu đề có sin, cos, tan")
    print("  [ ] Có kết luận cho từng công thức và nhận xét sai số, ổn định")
    print("-" * 90)
    with open(f"bai_lam_euler_{ten_bai}.txt", "w", encoding="utf-8") as f:
        f.write("\n".join(BL) + "\n")
    print(f"Đã lưu: ket_qua_{ten_bai}.txt (đầy đủ), bai_lam_euler_{ten_bai}.txt (gọn), ket_qua_{ten_bai}.csv (mọi bước)")
    ve_do_thi(ten_bai, H, T_, Y, ref)
    return H, T_, Y


def ve_do_thi(ten_bai, H, t, Y, ref):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("(Chưa có matplotlib nên không vẽ đồ thị: pip install matplotlib)")
        return
    fig, axs = plt.subplots(H.m, 1, figsize=(8, 2.8 * H.m + 0.6), squeeze=False)
    for j in range(H.m):
        ax = axs[j, 0]
        for k, st in zip(range(3), ["-", "--", ":"]):
            ax.plot(t, Y[k, :, j], st, lw=1.3, label=PP[k])
        if ref is not None and j < ref.shape[1]:
            ax.plot(t, ref[:, j], "k-", lw=0.7, alpha=0.7, label="Nghiệm đúng" if H.yex else "Tham chiếu (scipy)")
        ax.set_ylabel(H.hien[j])
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    axs[-1, 0].set_xlabel(H.t)
    fig.suptitle(f"Bài {ten_bai}  (h = {H.h:g})")
    fig.tight_layout()
    fig.savefig(f"do_thi_{ten_bai}.png", dpi=140)
    plt.close(fig)
    print(f"Đã vẽ: do_thi_{ten_bai}.png")


def ve_mien_on_dinh():
    """Vẽ miền ổn định tuyệt đối của 3 công thức."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = np.linspace(-4, 4, 801)
    X, Yy = np.meshgrid(x, x)
    Z = X + 1j * Yy
    mien = [np.abs(1 + Z) < 1, np.abs(1 - Z) > 1, Z.real < 0]
    tieu_de = ["Euler hiện: |1+z| < 1", "Euler ẩn: |1-z| > 1", "Hình thang: Re z < 0"]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
    for ax, M, td in zip(axs, mien, tieu_de):
        ax.contourf(X, Yy, M.astype(float), levels=[0.5, 1.5], colors=["#9ecae1"])
        ax.contour(X, Yy, M.astype(float), levels=[0.5], colors="k", linewidths=0.8)
        ax.axhline(0, color="gray", lw=0.6); ax.axvline(0, color="gray", lw=0.6)
        ax.set_aspect("equal"); ax.set_title(td); ax.set_xlabel("Re z"); ax.set_ylabel("Im z")
    fig.suptitle("Miền ổn định tuyệt đối (vùng tô màu), z = hλ")
    fig.tight_layout()
    fig.savefig("mien_on_dinh.png", dpi=140)
    plt.close(fig)
    print("  Đã vẽ: mien_on_dinh.png")


# =====================================================================
#                    NHẬP DỮ LIỆU TRÊN TERMINAL
# =====================================================================
def hoi(cau, md=None):
    while True:
        s = input(f"  {cau}" + (f" [Enter = {md}]" if md is not None else "") + (" " if cau.endswith("=") else ": ")).strip()
        if s or md is not None: return s or str(md)


def hoi_so(cau, md=None):
    while True:
        try:
            v = float(ma_hoa([doc(hoi(cau, md))])({})[0])
            if np.isfinite(v): return v
        except Exception:
            pass
        print("   ! Không đọc được số, nhập lại.")


def hoi_bieu_thuc(cau, bien, trong=False):
    """bien: các biến được phép dùng (v, w là tên trong máy của y', y'')."""
    while True:
        s = hoi(cau, "" if trong else None) if not trong else input(f"  {cau}: ").strip()
        if not s and trong: return None
        try:
            n = doc(s)
            ham = {id(c.func) for c in ast.walk(n) if isinstance(c, ast.Call)}
            la_ = {c.id for c in ast.walk(n) if isinstance(c, ast.Name) and id(c) not in ham} - set(bien) - {"pi"}
            if not la_: return s
            loi = "có kí hiệu lạ: " + ", ".join(sorted(la_))
        except Exception as e:
            loi = "viết sai cú pháp, nhân phải có dấu *" if isinstance(e, SyntaxError) else str(e)
        cho = ", ".join({"v": "y'", "w": "y''"}.get(b, b) if "y" in bien and "v" in bien else b for b in bien)
        print(f"   ! Biểu thức chưa đúng ({loi}). Chỉ dùng: {cho}, pi và các hàm đã nêu.")


def nhap_de():
    print("\n  NHẬP ĐỀ (x^2 là bình phương, nhân phải có dấu *)")
    print("    1) Hệ phương trình cấp 1 (1 đến 3 phương trình):  x' = f(t, x, y, z), ...")
    print("    2) Phương trình cấp 1 đến 3:  y^(k) = f(t, y, y', y'')")
    loai = hoi("Chọn dạng (1/2)", 1)
    while loai not in ("1", "2"):
        loai = hoi("Chỉ nhập 1 hoặc 2", 1)
    cam = set(_NS) | {"v", "w"}
    while True:
        b = hoi("Tên biến độc lập (đề viết y'(t) thì là t, y'(x) thì là x)", "t")
        if b.isidentifier() and b not in cam | {"y"}: break
        print("   ! Chọn tên khác, ví dụ t hoặc x.")
    if loai == "1":
        m = min(max(int(hoi_so("Số phương trình (1, 2, 3)", 1)), 1), 3)
        mac = [c for c in (["y"] if m == 1 else ["x", "y", "z", "u"]) if c != b][:m]
        while True:
            ten = hoi("Tên các ẩn, cách nhau dấu cách", " ".join(mac)).split()
            if len(ten) == len(set(ten)) == m and b not in ten and all(c.isidentifier() and c not in _NS for c in ten): break
            print(f"   ! Cần đúng {m} tên khác nhau, khác '{b}' và khác tên hàm. Ví dụ: {' '.join(mac)}")
        f = [hoi_bieu_thuc(f"{c}' =", [b] + ten) for c in ten]
        t0 = hoi_so(f"{b}0", 0)
        d = dict(loai="he", ten=ten, f=f, x0=[hoi_so(f"{c}({t0:g}) =") for c in ten])
    else:
        k = min(max(int(hoi_so("Cấp của phương trình (1, 2, 3)", 2)), 1), 3)
        f = hoi_bieu_thuc("y" + "'" * k + " =", [b] + ["y", "v", "w"][:k])
        t0 = hoi_so(f"{b}0", 0)
        d = dict(loai="cap", cap=k, f=f, x0=[hoi_so(f"{c}({t0:g}) =") for c in ["y", "y'", "y''"][:k]])
        ten = ["y"]
    while True:
        T, h = hoi_so("T (điểm cuối)"), hoi_so("h (bước)", 0.1)
        sb = (T - t0) / h if h > 0 else 0
        if sb > 0.5 and abs(sb - round(sb)) < 1e-6 * max(1, sb): break
        print(f"   ! Cần T > {t0:g}, h > 0 và (T - {b}0)/h là số nguyên.")
    d.update(bien=b, t0=t0, T=T, h=h)
    d["chinh_xac"] = hoi_bieu_thuc(f"Nghiệm đúng {ten[0]}({b}) nếu biết (Enter để bỏ qua)", [b], True)
    return d


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    if len(sys.argv) > 1:
        if sys.argv[1] == "m":
            ve_mien_on_dinh()
        elif sys.argv[1] in DU_LIEU:
            giai(sys.argv[1], DU_LIEU[sys.argv[1]], "lap" if "lap" in sys.argv[2:] else "newton")
        else:
            sys.exit("Chọn một trong: " + ", ".join(DU_LIEU) + ", m")
        return
    while True:
        c = input("\nGõ a, b, c, d, e, f để giải Câu 33; m để vẽ miền ổn định; hoặc Enter để NHẬP ĐỀ MỚI: ").strip()
        try:
            if c == "m":
                ve_mien_on_dinh()
            else:
                ten, d = (c, DU_LIEU[c]) if c in DU_LIEU else (None, nhap_de())
                ten = ten or hoi("Tên bài (dùng đặt tên file)", "bai_moi")
                cach = "lap" if hoi("Giải phương trình ẩn bằng: 1) Newton   2) Lặp đơn", 1) == "2" else "newton"
                print()
                giai(ten, d, cach)
        except ValueError as e:
            print(f"   ! {e}")
        if input("\nGiải bài khác? (y/n) [Enter = n]: ").strip().lower() != "y": break


if __name__ == "__main__":
    main()
