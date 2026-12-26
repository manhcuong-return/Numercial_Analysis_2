# -*- coding: utf-8 -*-
"""
TÍNH GẦN ĐÚNG TÍCH PHÂN - IN RA BÀI LÀM HOÀN CHỈNH

  Dạng 1 (Câu 27): cho hàm f(x), đoạn [a; b] và sai số ε
      -> điểm giữa, hình thang, Simpson; tự tìm M2, M4, tự chọn số đoạn chia để sai số ≤ ε
  Dạng 2 (Câu 28): cho hàm f dưới dạng bảng
      -> điểm giữa, hình thang, Simpson, Newton-Cotes (n tùy chọn), kèm đánh giá sai số

CÁCH DÙNG
    python tich_phan.py            -> hỏi dữ liệu
    python tich_phan.py 27a        -> giải đề có sẵn: 27a, 27b, 27c, 27d, 28a, 28b, vd (bảng trong slide)
    python tich_phan.py tatca      -> giải tất cả đề của Câu 27 và Câu 28
  Câu 28 cần file data câu 19 (.xlsx) đặt cùng thư mục với chương trình.
CÁCH VIẾT HÀM: x^2 hoặc x**2; nhân phải có dấu *; dùng được exp, ln (= log), sin, cos, tan, sqrt, atan,
    sinh, cosh, tanh, abs, pi.   Ví dụ:  exp(-x^2)   1/ln(ln(2*x))   x*f + sqrt(x)
KẾT QUẢ LƯU: bai_lam_<tên>.txt
CẦN: numpy; openpyxl để đọc file .xlsx  (pip install numpy openpyxl)
"""
import ast
import os
import re
import sys
from fractions import Fraction as PS
from math import ceil, factorial, floor, fsum, gcd, log10
import numpy as np

# =====================================================================
#                           ĐỀ CÓ SẴN
# =====================================================================
DE_HAM = {
    "27a": dict(f="exp(-x^2)", a="0", b="2", eps="10^(-5)",
                d2="(4*x^2 - 2)*exp(-x^2)", d4="(16*x^4 - 48*x^2 + 12)*exp(-x^2)"),
    "27b": dict(f="1/(1+x^2)", a="1", b="3", eps="10^(-6)",
                d2="(6*x^2 - 2)/(1+x^2)^3", d4="24*(5*x^4 - 10*x^2 + 1)/(1+x^2)^5"),
    "27c": dict(f="1/ln(ln(2*x))", a="2", b="5", eps="10^(-7)", dat=[("u", "ln(2*x)"), ("v", "ln(u)")],
                d2="(u*v + v + 2)/(x^2*u^2*v^3)",
                d4="(6*u^3*v^3 + 11*u^2*v^3 + 22*u^2*v^2 + 12*u*v^3 + 36*u*v^2 + 36*u*v + 6*v^3 + 22*v^2 + 36*v + 24)"
                   "/(x^4*u^4*v^5)"),
    "27d": dict(f="1/sqrt(x^2+3*x+1)", a="1", b="3", eps="0.5*10^(-5)", dat=[("s", "x^2 + 3*x + 1")],
                d2="(8*x^2 + 24*x + 23)/(4*s^2*sqrt(s))",
                d4="3*(128*x^4 + 768*x^3 + 2208*x^2 + 3168*x + 1803)/(16*s^4*sqrt(s))"),
}
DE_BANG = {
    "28a": dict(g="f", i0=0, i1=40, ns=[4, 5, 6]),
    "28b": dict(g="x*f + sqrt(x)", i0=0, i1=60, ns=[4, 5, 6]),
}
VI_DU = [(1, 1.0806), (1.2, 0.2608), (1.4, -0.7589), (1.6, -1.6712), (1.8, -1.9903), (2, -1.3073), (2.2, 0.2545),
         (2.4, 1.7325), (2.6, 1.7769), (2.8, 0.028), (3, -1.8223), (3.2, -1.3714), (3.4, 1.0699)]
N_MAX = 10_000_000       # số đoạn chia tối đa
_NS = {"exp": np.exp, "sin": np.sin, "cos": np.cos, "tan": np.tan, "log": np.log, "ln": np.log, "sqrt": np.sqrt,
       "pi": np.pi, "abs": np.abs, "sinh": np.sinh, "cosh": np.cosh, "tanh": np.tanh, "atan": np.arctan, "sign": np.sign}


class LoiDe(ValueError):
    """Lỗi do dữ liệu nhập vào."""


# =====================================================================
#        BIỂU THỨC: ĐỌC, TÍNH ĐẠO HÀM, VIẾT RA DẠNG ĐẸP
# =====================================================================
def doc(s):
    """Chuỗi -> cây biểu thức (^ là lũy thừa)."""
    s = s.replace("^", "**").strip()
    n = ast.parse(s, mode="eval").body
    for c in ast.walk(n):
        if isinstance(c, ast.Call) and not (isinstance(c.func, ast.Name) and callable(_NS.get(c.func.id))
                                            and len(c.args) == 1 and not c.keywords):
            raise LoiDe("có hàm lạ hoặc thiếu dấu *")
        if not isinstance(c, (ast.BinOp, ast.UnaryOp, ast.Constant, ast.Name, ast.Call, ast.Load, ast.Add, ast.Sub,
                              ast.Mult, ast.Div, ast.Pow, ast.USub, ast.UAdd)):
            raise LoiDe("có kí hiệu không dùng được")
        if isinstance(c, ast.Constant) and type(c.value) not in (int, float):
            raise LoiDe("có hằng số không hợp lệ")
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


DUOI = str.maketrans("0123456789+n", "₀₁₂₃₄₅₆₇₈₉₊ₙ")
TREN = str.maketrans("0123456789+-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻")


def duoi(n):
    return str(n).translate(DUOI)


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
            return (f"|{u}|" if f == "abs" else (f"√{u}" if u.isalnum() else f"√({u})") if f == "sqrt" else f"{'ln' if f == 'log' else f}({u})"), 5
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


def ham_so(cay, bien):
    """Cây biểu thức -> hàm số tính được trên mảng numpy."""
    ma = compile(ast.fix_missing_locations(ast.Expression(cay)), "<f>", "eval")

    def F(*gt):
        with np.errstate(all="ignore"):
            v = eval(ma, {"__builtins__": {}}, {**_NS, **dict(zip(bien, gt))})
        v = np.asarray(v)
        if np.iscomplexobj(v): v = np.where(v.imag == 0, v.real, np.nan)
        return np.broadcast_to(np.asarray(v, dtype=float), np.shape(gt[0])).copy()
    return F


# ---------------------------------------------------------------------
#  Đạo hàm cấp cao tại điểm bằng chuỗi Taylor: mỗi đại lượng là dãy hệ số
#  u[0], u[1], ..., u[K] của (x - x0)^k; f^(k)(x0) = k!·u[k]. Không có sai số cắt cụt.
# ---------------------------------------------------------------------
def _nhan(u, v):
    return np.array([sum(u[j] * v[k - j] for j in range(k + 1)) for k in range(len(u))])


def _chia(u, v):
    w = np.zeros_like(u)
    for k in range(len(u)):
        w[k] = (u[k] - sum(w[j] * v[k - j] for j in range(k))) / v[0]
    return w


def _tich_phan(dw, w0):
    return np.array([w0] + [dw[k - 1] / k for k in range(1, len(dw))])


def _dao_ham(u):
    return np.array([(k + 1) * u[k + 1] for k in range(len(u) - 1)] + [np.zeros_like(u[0])])


def _mu(u, c):
    if c == int(c) and 0 <= c <= 30:
        w = np.zeros_like(u)
        w[0] = 1
        for _ in range(int(c)): w = _nhan(w, u)
        return w
    w = np.zeros_like(u)
    w[0] = u[0] ** c
    for k in range(1, len(u)):
        w[k] = sum((c * j - (k - j)) * u[j] * w[k - j] for j in range(1, k + 1)) / (k * u[0])
    return w


def _exp(u):
    w = np.zeros_like(u)
    w[0] = np.exp(u[0])
    for k in range(1, len(u)):
        w[k] = sum(j * u[j] * w[k - j] for j in range(1, k + 1)) / k
    return w


def _sin_cos(u, dau):
    s, c = np.zeros_like(u), np.zeros_like(u)
    s[0], c[0] = (np.sin(u[0]), np.cos(u[0])) if dau < 0 else (np.sinh(u[0]), np.cosh(u[0]))
    for k in range(1, len(u)):
        s[k] = sum(j * u[j] * c[k - j] for j in range(1, k + 1)) / k
        c[k] = dau * sum(j * u[j] * s[k - j] for j in range(1, k + 1)) / k
    return s, c


def taylor(n, x, K):
    """Hệ số Taylor cấp 0..K của biểu thức n (theo biến x) tại các điểm của mảng x."""
    if isinstance(n, ast.Constant) or isinstance(n, ast.Name):
        w = np.zeros((K + 1, len(x)))
        if isinstance(n, ast.Constant): w[0] = n.value
        elif n.id == "pi": w[0] = np.pi
        else:
            w[0] = x
            if K: w[1] = 1
        return w
    if isinstance(n, ast.UnaryOp): return -taylor(n.operand, x, K)
    if isinstance(n, ast.Call):
        u, f = taylor(n.args[0], x, K), n.func.id
        if f == "exp": return _exp(u)
        if f in ("ln", "log"): return _tich_phan(_chia(_dao_ham(u), u), np.log(u[0]))
        if f == "sqrt": return _mu(u, 0.5)
        if f in ("sin", "cos", "tan"):
            s, c = _sin_cos(u, -1)
            return s if f == "sin" else c if f == "cos" else _chia(s, c)
        if f in ("sinh", "cosh", "tanh"):
            s, c = _sin_cos(u, 1)
            return s if f == "sinh" else c if f == "cosh" else _chia(s, c)
        if f == "atan":
            m = _nhan(u, u)
            m[0] += 1
            return _tich_phan(_chia(_dao_ham(u), m), np.arctan(u[0]))
        if f == "abs": return u * np.sign(u[0])
        w = np.zeros_like(u)                                     # sign
        w[0] = np.sign(u[0])
        return w
    a, o = taylor(n.left, x, K), n.op
    if isinstance(o, ast.Pow) and not co_bien(n.right, "x"):
        return _mu(a, float(taylor(n.right, x[:1], 0)[0, 0]))
    b = taylor(n.right, x, K)
    if isinstance(o, ast.Add): return a + b
    if isinstance(o, ast.Sub): return a - b
    if isinstance(o, ast.Mult): return _nhan(a, b)
    if isinstance(o, ast.Div): return _chia(a, b)
    return _exp(_nhan(b, _tich_phan(_chia(_dao_ham(a), a), np.log(a[0]))))


def dh(cay, k, x):
    """f^(k) tại các điểm x."""
    with np.errstate(all="ignore"):
        return taylor(cay, np.atleast_1d(np.asarray(x, dtype=float)), k)[k] * factorial(k)


def co_gay(cay, a, b):
    """f có |u| hoặc sign(u) với u đổi dấu trong (a; b): f không có đạo hàm tại đó."""
    x = np.linspace(a, b, 4001)
    for c in ast.walk(cay):
        if isinstance(c, ast.Call) and c.func.id in ("abs", "sign"):
            u = ham_so(c.args[0], ["x"])(x)
            if np.min(u) < 0 < np.max(u): return True
    return False


def tim_max(cay, k, a, b, luoi=4000):
    """max|f^(k)| trên [a; b]: so sánh hai đầu và các điểm tới hạn (f^(k+1) đổi dấu).
       Trả về (M, danh sách điểm xét (x, f^(k)(x)), f^(k+1) có đổi dấu không) hoặc None nếu f^(k) không bị chặn."""
    x = np.linspace(a, b, luoi + 1)
    v, d = dh(cay, k, x), dh(cay, k + 1, x)
    if not np.all(np.isfinite(v)): return None
    diem = [(a, v[0]), (b, v[-1])]
    lon = np.max(np.abs(d[np.isfinite(d)])) if np.any(np.isfinite(d)) else 0
    d = np.where(np.isfinite(d) & (np.abs(d) > 1e-11 * lon), d, 0.0)     # bỏ nhiễu làm tròn quanh 0
    kh = [i for i in range(len(x)) if d[i] != 0]
    for i, j in zip(kh, kh[1:]):
        if d[i] * d[j] < 0:
            l, r = x[i], x[j]
            for _ in range(80):
                c = (l + r) / 2
                if d[i] * dh(cay, k + 1, c)[0] > 0: l = c
                else: r = c
            diem.append(((l + r) / 2, dh(cay, k, (l + r) / 2)[0]))
    M = max(np.max(np.abs(v)), max(abs(t[1]) for t in diem))
    return M, sorted(diem), len(diem) > 2


# =====================================================================
#                    VIẾT SỐ
# =====================================================================
def mu10(e):
    return "10" + str(e).translate(TREN)


def lt(v, cs=3):
    """Làm tròn LÊN cs chữ số có nghĩa (dùng cho cận sai số và M). Trả về số."""
    if v == 0 or not np.isfinite(v): return float(v)
    e = floor(log10(abs(v))) - cs + 1
    return float(PS(ceil(round(v / 10.0 ** e, 6))) * PS(10) ** e)


def ss(v, cs=3):
    """Viết cận sai số (đã làm tròn lên), dạng a·10^b khi nhỏ."""
    return sg(lt(v, cs), max(cs, 6)) if v >= 1e-3 else sg(lt(v, cs), cs) if v else "0"


def ss_nho(v, eps):
    """Viết cận sai số v ≤ eps với đủ chữ số để thấy rõ v < eps."""
    cs = 3
    while cs < 8 and lt(v, cs) >= eps: cs += 1
    return ss(v, cs)


def tp(v, d):
    return f"{v:.{d}f}"


def ng(v, d):
    return f"({tp(v, d)})" if v < 0 else tp(v, d)


def ps(q):
    return str(q)


# =====================================================================
#        DẠNG 1: HÀM CHO BẰNG CÔNG THỨC, CHO TRƯỚC SAI SỐ ε
# =====================================================================
#          tên          cấp   mẫu của công thức sai số (b-a)·M·h^cấp/mẫu
PP = {"G": ("Điểm giữa", 2, 24), "T": ("Hình thang", 2, 12), "S": ("Simpson", 4, 180)}


def tinh(F, a, b, loai, n):
    """Tính I* với n đoạn chia (Simpson: n chẵn). Trả về I*, các nút, giá trị hàm, các tổng con."""
    h = (b - a) / n
    if loai == "G":
        x = a + h * (np.arange(n) + 0.5)
        y = F(x)
        S = fsum(y)
        return h * S, x, y, (S,)
    x = a + h * np.arange(n + 1)
    x[-1] = b
    y = F(x)
    if loai == "T":
        S = fsum(y[1:-1])
        return h / 2 * (y[0] + 2 * S + y[-1]), x, y, (S,)
    s1, s2 = fsum(y[1:-1:2]), fsum(y[2:-1:2])
    return h / 3 * (y[0] + 4 * s1 + 2 * s2 + y[-1]), x, y, (s1, s2)


def cau_ham(ten, de, gay=False):
    """Giải dạng 1, trả về (các dòng bài làm, kết quả)."""
    cay = doc(de["f"])
    la_ = {c.id for c in ast.walk(cay) if isinstance(c, ast.Name)} - {"x"} - set(_NS)
    if la_: raise LoiDe("f(x) có kí hiệu lạ: " + ", ".join(sorted(la_)))
    so_ = lambda s: float(ham_so(doc(str(s)), [])() if False else np.asarray(eval(compile(ast.fix_missing_locations(
        ast.Expression(doc(str(s)))), "<so>", "eval"), {"__builtins__": {}}, _NS)))
    a, b, eps = so_(de["a"]), so_(de["b"]), so_(de["eps"])
    if not (np.isfinite(a) and np.isfinite(b) and a < b): raise LoiDe("Cần a < b.")
    if not 1e-13 < eps < 1: raise LoiDe("Cần 10^(-13) < ε < 1.")
    F = ham_so(cay, ["x"])
    if not np.all(np.isfinite(F(np.linspace(a, b, 4001)))):
        raise LoiDe("f(x) không xác định (hoặc vô hạn) tại một điểm của [a; b], không áp dụng trực tiếp được.")
    ta, tb, te = (viet(doc(str(de[k]))) for k in ("a", "b", "eps"))
    te = re.sub(r"10\^\((-?\d+)\)", lambda t: mu10(t[1]), te)
    d = ceil(-log10(eps) - 1e-9) + 3                       # số chữ số thập phân viết trong bài
    D, KQ = [], {}
    v = D.append
    L = b - a
    fx = viet(cay)
    v(f"Đề bài: Tính gần đúng  I = ∫ f(x)dx  trên [{ta}; {tb}],  f(x) = {fx},  với sai số ε = {te},")
    v("bằng phương pháp điểm giữa, phương pháp hình thang và phương pháp Simpson.")
    v("")
    v("Bài làm")
    v("")
    v("1. Công thức và sai số")
    v(f"   a = {ta},  b = {tb},  b - a = {sg(L, 8)}. Chia [a; b] thành N phần bằng nhau, h = (b - a)/N, xᵢ = a + ih, yᵢ = f(xᵢ).")
    v("   I là giá trị đúng, I* là giá trị gần đúng, Mₖ = max|f⁽ᵏ⁾(x)| trên [a; b].")
    v("   * Điểm giữa:   I* = h·[f(x̄₁) + f(x̄₂) + ... + f(x̄_N)],   x̄ᵢ = a + (i - 1/2)h")
    v("                  |I - I*| ≤ M₂(b - a)h²/24")
    v("   * Hình thang:  I* = (h/2)·(y₀ + 2y₁ + 2y₂ + ... + 2y_(N-1) + y_N)")
    v("                  |I - I*| ≤ M₂(b - a)h²/12")
    v("   * Simpson (N chẵn):  I* = (h/3)·(y₀ + 4σ₁ + 2σ₂ + y_N)")
    v("                  σ₁ = y₁ + y₃ + ... + y_(N-1),   σ₂ = y₂ + y₄ + ... + y_(N-2)")
    v("                  |I - I*| ≤ M₄(b - a)h⁴/180")
    v("")
    v("2. Tìm M₂ và M₄")
    M = {}
    dat = de.get("dat", [])
    biet = {2: de.get("d2"), 4: de.get("d4")}
    for k in biet:                                          # công thức đạo hàm viết sẵn: kiểm tra lại bằng số
        if biet[k]:
            gt = {"x": np.linspace(a, b, 9)}
            for t, bt in dat: gt[t] = ham_so(doc(bt), list(gt))(*gt.values())
            w = ham_so(doc(biet[k]), list(gt))(*gt.values())
            c = dh(cay, k, gt["x"])
            if np.max(np.abs(w - c)) > 1e-7 * (1 + np.max(np.abs(c))): biet[k] = None
    if dat and all(biet.values()): v("   Đặt " + ",  ".join(f"{t} = {viet(doc(bt))}" for t, bt in dat) + ".")
    c = cay
    for k in (2, 4):
        kh = "f''" if k == 2 else "f⁽⁴⁾"
        kh1 = "f'''" if k == 2 else "f⁽⁵⁾"
        if biet[k]: bt = viet(doc(biet[k]))
        else:
            c = dao_ham(dao_ham(c, "x"), "x") if k == 2 or biet[2] is None or c is not cay else \
                dao_ham(dao_ham(dao_ham(dao_ham(c, "x"), "x"), "x"), "x")
            bt = viet(c)
        if len(bt) <= 170: v(f"   {kh}(x) = {bt}")
        else: v(f"   {kh}(x): lấy đạo hàm liên tiếp {k} lần (biểu thức dài, tính giá trị bằng máy).")
        r = None if gay or co_gay(cay, a, b) else tim_max(cay, k, a, b)
        if r is None:
            v(f"      {kh} không tồn tại hoặc không bị chặn trên cả đoạn [{ta}; {tb}] nên không dùng được công thức chứa M{duoi(k)}.")
            M[k] = None
            continue
        Mk, diem, co = r
        if not co and max(abs(t[1]) for t in diem) < Mk * (1 - 1e-9): co = None
        if Mk < 1e-9 * (1 + np.max(np.abs(F(np.linspace(a, b, 101))))):
            v(f"      ⇒  M{duoi(k)} = 0.")
            M[k] = 0.0
            continue
        if all(abs(t[1] - diem[0][1]) < 1e-9 * Mk for t in diem) and len(diem) == 2:
            v(f"      {kh} là hằng số.")
        elif co:
            tt = [t[0] for t in diem if a < t[0] < b]
            v(f"      {kh1}(x) = 0 trên ({ta}; {tb}) tại x ≈ " + ";  ".join(sg(t, 4) for t in tt[:6]) + ("; ..." if len(tt) > 6 else "")
              + ". So sánh giá trị tại các điểm này và hai đầu:")
        else:
            v(f"      {kh1}(x) không đổi dấu trên ({ta}; {tb}) nên {kh} đơn điệu, |{kh}| lớn nhất tại một trong hai đầu:")
        if len(diem) > 7: diem = sorted(sorted(diem, key=lambda t: -abs(t[1]))[:6])
        v("      " + ";   ".join(f"{kh}({sg(x, 4)}) {'=' if abs(y - round(y, 4)) < 1e-9 else '≈'} {sg(y, 4) if abs(y) >= 1e-3 or y == 0 else sg(y, 3)}"
                                 for x, y in diem))
        dung = abs(Mk - round(Mk, 4)) < 1e-9 * max(1, Mk)
        M[k] = round(Mk, 4) if dung else lt(Mk, 5)
        v(f"      ⇒  M{duoi(k)} = {sg(M[k])}" + ("" if dung else "  (đã làm tròn lên)"))
    for loai in "GTS":                                      # đủ chữ số để N nhỏ nhất vẫn đạt ε sau khi làm tròn
        _, cap, mau = PP[loai]
        if M[cap]:
            n = max(1, ceil((M[cap] * L ** (cap + 1) / (mau * eps)) ** (1 / cap) - 1e-9))
            n += n % 2 if loai == "S" else 0
            while d < ceil(-log10(eps) - 1e-9) + 5 and M[cap] * L * (L / n) ** cap / mau + 0.5 * 10.0 ** -d > eps: d += 1
    for z, loai in enumerate("GTS"):
        t, cap, mau = PP[loai]
        Mk, k = M[2 if cap == 2 else 4], 2 if cap == 2 else 4
        v("")
        v(f"{z + 3}. Phương pháp {t[0].lower() + t[1:] if loai != 'S' else t}")
        if Mk is None:
            n, R_cu = 6, np.inf
            truoc = tinh(F, a, b, loai, n)[0]
            while True:
                n *= 2
                if n > N_MAX: raise LoiDe("Cần quá nhiều đoạn chia, hãy tăng ε.")
                nay = tinh(F, a, b, loai, n)[0]
                R = abs(nay - truoc)
                if max(R, R_cu) + 0.5 * 10.0 ** -d <= eps: break
                truoc, R_cu = nay, R
            v(f"   Không có M{duoi(k)} nên lấy N = 6, 12, 24, ... cho đến khi độ lệch giữa hai kết quả liên tiếp không quá ε")
            v("   trong hai lần liền nhau (đây là ước lượng thực hành, không phải cận chặt).")
            v(f"   Dừng ở N = {n}:  |I*(N) - I*(N/2)| = {ss(R)} ≤ ε.")
            uoc = True
        else:
            can = (Mk * L ** (cap + 1) / (mau * eps)) ** (1 / cap)
            n = max(1, ceil(can - 1e-9))
            if loai == "S": n = max(2, n + n % 2)
            R = Mk * L * (L / n) ** cap / mau
            n0 = n
            while R + 0.5 * 10.0 ** -d > eps and n < N_MAX:
                n += 2 if loai == "S" else 1
                R = Mk * L * (L / n) ** cap / mau
            if n > N_MAX: raise LoiDe(f"Phương pháp {t} cần N = {n} đoạn chia: ε quá nhỏ hoặc f biến thiên quá mạnh trên [a; b].")
            v(f"   Cần  |I - I*| ≤ M{duoi(k)}(b - a)h{'²' if cap == 2 else '⁴'}/{mau} = M{duoi(k)}(b - a){'³' if cap == 2 else '⁵'}"
              f"/({mau}N{'²' if cap == 2 else '⁴'}) ≤ ε")
            can_ = f"√({sg(Mk)}·{sg(L, 8)}³/({mau}·{te}))" if cap == 2 else f"⁴√({sg(Mk)}·{sg(L, 8)}⁵/({mau}·{te}))"
            v(f"   ⇔  N ≥ {can_} ≈ {can:.3f}." + (f"  Chọn N = {n}" + (" (N phải chẵn" if loai == "S" else "")
              + ("" if n == n0 else ("; " if loai == "S" else " (") + "lấy dư một chút để bù sai số làm tròn khi viết kết quả")
              + (")." if loai == "S" or n > n0 else ".")))
            uoc = False
        I, x, y, S = tinh(F, a, b, loai, n)
        h = L / n
        v(f"   h = {sg(L, 8)}/{n}" + ("" if n == 1 else f" {'=' if abs(h - round(h, 8)) < 1e-15 else '≈'} {sg(h, 8)}")
          + ".  Bảng giá trị" + (" (viết một số dòng, tính bằng máy đủ mọi nút):" if len(x) > 26 else ":"))
        ki = "x̄ᵢ" if loai == "G" else "xᵢ"
        v(f"      {'i':>8} {ki:>12} {'f(' + ki + ')':>{d + 8}}")
        chi = list(range(len(x))) if len(x) <= 26 else [0, 1, 2, 3, None] + list(range(len(x) - 3, len(x)))
        for i in chi:
            v(f"      {'...':>8}" if i is None else f"      {i + (loai == 'G'):>8} {x[i]:>12.6f} {y[i]:>{d + 7}.{d}f}")
        if loai == "G":
            v(f"   Tổng các f(x̄ᵢ) = {tp(S[0], d)}")
            v(f"   I* = h·Σf(x̄ᵢ) = ({sg(L, 8)}/{n})·{ng(S[0], d)} = {tp(I, d)}")
        elif loai == "T":
            v(f"   y₀ + y{duoi(n)} = {tp(y[0], d)} + {ng(y[-1], d)} = {tp(y[0] + y[-1], d)};   y₁ + ... + y{duoi(n - 1)} = {tp(S[0], d)}")
            v(f"   I* = (h/2)·[(y₀ + y{duoi(n)}) + 2(y₁ + ... + y{duoi(n - 1)})]")
            v(f"      = ({sg(L, 8)}/{2 * n})·[{tp(y[0] + y[-1], d)} + 2·{ng(S[0], d)}] = {tp(I, d)}")
        else:
            v(f"   y₀ + y{duoi(n)} = {tp(y[0] + y[-1], d)};   σ₁ = {tp(S[0], d)};   σ₂ = {tp(S[1], d)}")
            v(f"   I* = (h/3)·(y₀ + 4σ₁ + 2σ₂ + y{duoi(n)})")
            v(f"      = ({sg(L, 8)}/{3 * n})·[{tp(y[0] + y[-1], d)} + 4·{ng(S[0], d)} + 2·{ng(S[1], d)}] = {tp(I, d)}")
        if not uoc:
            v(f"   Sai số: |I - I*| ≤ {sg(Mk)}·{sg(L, 8)}·({sg(L, 8)}/{n}){'²' if cap == 2 else '⁴'}/{mau} ≈ {ss_nho(R, eps)} < ε = {te}.")
        KQ[loai] = (I, R, n)
    v("")
    v("6. Kiểm tra bằng lưới phủ và kết luận")
    v("   Tính lại với số đoạn chia gấp đôi (2N). Sai số ước lượng: |I - I*(2N)| ≈ |I*(2N) - I*(N)|/(2ᵖ - 1),")
    v("   p = 2 với điểm giữa và hình thang, p = 4 với Simpson.")
    v("")
    hd = f"   {'Phương pháp':<12} {'N':>8} {'I* = I*(N)':>{d + 6}} {'cận sai số':>13} {'I*(2N)':>{d + 6}} {'ước lượng |I - I*(2N)|':>24}"
    v(hd)
    v("   " + "-" * (len(hd) - 3))
    for loai in "GTS":
        I, R, n = KQ[loai]
        I2 = tinh(F, a, b, loai, 2 * n)[0]
        v(f"   {PP[loai][0]:<12} {n:>8} {tp(I, d):>{d + 6}} {ss_nho(R, eps):>13} {tp(I2, d):>{d + 6}} {ss(abs(I2 - I) / (2 ** PP[loai][1] - 1), 2) if abs(I2 - I) > 1e-15 else '0':>24}")
    lech = max(KQ[p][0] for p in KQ) - min(KQ[p][0] for p in KQ)
    if lech > 2 * eps and not gay and None not in M.values():
        return cau_ham(ten, de, True)                       # f không đủ trơn: công thức sai số không đúng, chuyển sang chia đôi lưới
    v("")
    v(f"   Ba kết quả lệch nhau nhiều nhất {ss(lech, 2)} ≤ 2ε, phù hợp với sai số đã đánh giá." if lech <= 2 * eps else
      f"   CHÚ Ý: ba kết quả lệch nhau {ss(lech, 2)} > 2ε, cần kiểm tra lại hàm f trên [a; b].")
    if None not in M.values(): v(f"   Kể cả sai số làm tròn khi viết {d} chữ số thập phân (≤ 0.5·{mu10(-d)}), sai số đều không vượt quá ε.")
    v("")
    v("   Kết luận:")
    for loai in "GTS":
        v(f"      {PP[loai][0]:<11}:  I ≈ {tp(KQ[loai][0], d)} ± {te}    (N = {KQ[loai][2]})")
    if None not in M.values() and KQ["S"][2] < KQ["G"][2]:
        v("   Với cùng sai số ε, phương pháp Simpson cần ít đoạn chia nhất.")
    return D, KQ


# =====================================================================
#            DẠNG 2: HÀM CHO DƯỚI DẠNG BẢNG
# =====================================================================
def da_thuc_w(n, bo=None):
    """Hệ số đa thức ∏(t - k), k = 0..n, k ≠ bo (bậc thấp đứng trước)."""
    w = [PS(1)]
    for k in range(n + 1):
        if k != bo:
            w = [(w[s - 1] if s else 0) - k * (w[s] if s < len(w) else 0) for s in range(len(w) + 1)]
    return w


def tp_da_thuc(w, a, b):
    return sum(c * (PS(b) ** (s + 1) - PS(a) ** (s + 1)) / (s + 1) for s, c in enumerate(w))


def he_so_H(n):
    """Hệ số Newton-Cotes H_i = ∫₀ⁿ ∏_(k≠i) (t - k)/(i - k) dt."""
    H = []
    for i in range(n + 1):
        mau = 1
        for k in range(n + 1):
            if k != i: mau *= i - k
        H.append(tp_da_thuc(da_thuc_w(n, i), 0, n) / mau)
    assert sum(H) == n
    return H


def he_so_K(n):
    """K_n = 1/(n+1)! · ∫₀ⁿ |t(t-1)...(t-n)| dt: sai số trên một nhóm n khoảng ≤ K_n·M_(n+1)·h^(n+2)."""
    w = da_thuc_w(n)
    return sum(abs(tp_da_thuc(w, k, k + 1)) for k in range(n)) / factorial(n + 1)


def mau_chung(H):
    D = 1
    for t in H: D = D * t.denominator // gcd(D, t.denominator)
    a = [int(t * D) for t in H]
    g = 0
    for t in a: g = gcd(g, t)
    return [t // g for t in a], PS(g, D)


def chia_nhom(n, N):
    """Ghép N khoảng thành các nhóm n khoảng; phần dư r dùng công thức bậc r (Simpson dư 1: 3 khoảng cuối dùng n = 3)."""
    m, r = divmod(N, n)
    if n == 2 and r == 1 and m >= 1: m, r = m - 1, 3
    return [(n, 0, m)] * (m > 0) + [(r, m * n, 1)] * (r > 0)


def ap_dung(y, h, n):
    """Newton-Cotes bậc n trên bảng y. Trả về I*, trọng số (chia h), các nhóm."""
    N = len(y) - 1
    w = [PS(0)] * (N + 1)
    nhom = chia_nhom(n, N)
    for q, s, m in nhom:
        H = he_so_H(q)
        for j in range(m):
            for i in range(q + 1): w[s + j * q + i] += H[i]
    return h * fsum(float(c) * t for c, t in zip(w, y)), w, nhom


def ap_dung_giua(y, h):
    """Điểm giữa: mỗi đoạn dài 2h lấy nút ở giữa. N lẻ thì khoảng cuối dùng hình thang."""
    N = len(y) - 1
    w = [PS(0)] * (N + 1)
    for i in range(1, N - N % 2, 2): w[i] = PS(2)
    if N % 2:
        w[N - 1] += PS(1, 2)
        w[N] += PS(1, 2)
    return h * fsum(float(c) * t for c, t in zip(w, y)), w


def chu_so_tp(ds):
    return max(len((f"{v:.12f}".rstrip("0").split(".") + [""])[1]) for v in ds)


def cau_bang(ten, de, bang, nguon):
    """Giải dạng 2, trả về (các dòng bài làm, kết quả)."""
    bang = sorted(bang)
    i0, i1, ns = de["i0"], de["i1"], de["ns"]
    if not 0 <= i0 < i1 < len(bang):
        raise LoiDe(f"Chỉ số mốc phải thỏa mãn 0 ≤ a < b ≤ {len(bang) - 1}.")
    cg = doc(de["g"])
    la_ = {c.id for c in ast.walk(cg) if isinstance(c, ast.Name)} - {"x", "f"} - set(_NS)
    if la_: raise LoiDe("Biểu thức có kí hiệu lạ: " + ", ".join(sorted(la_)) + " (chỉ dùng x và f)")
    X, f = (np.array(t) for t in zip(*bang[i0:i1 + 1]))
    N = len(X) - 1
    h = (X[-1] - X[0]) / N
    if np.max(np.abs(np.diff(X) - h)) > 1e-8 * max(1, abs(X[-1])): raise LoiDe("Các mốc trong [a; b] không cách đều.")
    if N < 2: raise LoiDe("Cần ít nhất 3 mốc.")
    h = float(f"{h:.12g}")
    for n in ns:
        if not 1 <= n <= 10: raise LoiDe("n của Newton-Cotes phải từ 1 đến 10.")
        if n > N: raise LoiDe(f"n = {n} lớn hơn số khoảng chia N = {N}.")
    G = ham_so(cg, ["x", "f"])
    y = G(X, f)
    if not np.all(np.isfinite(y)): raise LoiDe("Biểu thức dưới dấu tích phân không xác định tại một mốc.")
    cs = chu_so_tp([t[1] for t in bang])
    ef = 0.5 * 10.0 ** -cs
    la_f = isinstance(cg, ast.Name) and cg.id == "f"
    dy = np.full(N + 1, ef) if la_f else np.maximum(np.abs(G(X, f + ef) - y), np.abs(G(X, f - ef) - y))   # sai số của y do f làm tròn
    d = cs + (0 if la_f else 1)
    dg = viet(cg, {"f": "f(x)"})
    ky = lambda i: "x" + duoi(i)
    D, KQ = [], []
    v = D.append
    A, B = sg(X[0], 8), sg(X[-1], 8)
    L = N * h
    v(f"Đề bài: Tính gần đúng  I = ∫ {'f(x)' if la_f else '[' + dg + ']'}dx  trên [a; b],  a = {ky(i0)} = {A},  b = {ky(i1)} = {B},")
    v(f"f(x) cho trong {nguon}, bằng công thức điểm giữa, hình thang, Simpson và Newton-Cotes")
    v(f"với n = {'; '.join(map(str, ns))}. Đánh giá sai số.")
    v("")
    v("Bài làm")
    v("")
    v("1. Dữ liệu và kí hiệu")
    v(f"   Từ {ky(i0)} đến {ky(i1)} có N = {N} khoảng cách đều, h = ({B} - {A})/{N} = {sg(h, 8)}; f cho với {cs} chữ số thập phân.")
    if i0: v(f"   Đánh số lại các mốc của đoạn [a; b] từ 0 đến {N}.")
    v(f"   Đặt yᵢ = {'f(xᵢ)' if la_f else viet(cg, {'f': 'f(xᵢ)', 'x': 'xᵢ'})}, i = 0, 1, ..., {N}.  I là giá trị đúng, I* là giá trị gần đúng.")
    v("")
    cot = 3 if la_f else 2
    hd1 = f"{'i':>4} {'xᵢ':>7} " + (f"{'yᵢ':>{d + 5}}" if la_f else f"{'f(xᵢ)':>{cs + 5}} {'yᵢ':>{d + 6}}")
    dong = -(-(N + 1) // cot)
    v("   " + "   |".join([hd1] * cot))
    v("   " + "-" * (len(hd1) * cot + 4 * (cot - 1)))
    for r in range(dong):
        o = []
        for c in range(cot):
            i = r + c * dong
            if i <= N:
                o.append(f"{i:>4} {sg(X[i], 6):>7} " + (f"{y[i]:>{d + 5}.{d}f}" if la_f else f"{f[i]:>{cs + 5}.{cs}f} {y[i]:>{d + 6}.{d}f}"))
        v("   " + "   |".join(o))
    v("")
    T = lambda t: tp(t, d)

    def Mk(k):
        """M_k ≈ max|Δ^k y|/h^k, trả về (max|Δ^k y|, M_k)."""
        t = np.diff(y, k)
        return (float(np.max(np.abs(t))), float(np.max(np.abs(t))) / h ** k) if len(t) else (None, None)

    def lam_tron(w):
        return h * float(sum(abs(float(c)) * e for c, e in zip(w, dy)))

    def ket(tenpp, I, R, w, n_tho, p):
        """Ghi sai số, tính lưới phủ nếu lưới 2h dùng được đúng công thức đó."""
        r = lam_tron(w)
        phu = None
        if n_tho is not None:
            I2 = n_tho()
            phu = abs(I - I2) / (2 ** p - 1)
            v(f"   Lưới phủ: với bước 2h = {sg(2 * h, 8)} được I*(2h) = {T(I2)};  "
              f"|I - I*| ≈ |I*(h) - I*(2h)|/(2{str(p).translate(TREN)} - 1) = {ss(phu, 2)}.")
        KQ.append((tenpp, I, R, r, phu))

    v("   Các công thức sai số cần Mₖ = max|y⁽ᵏ⁾(x)| trên [a; b]. Vì hàm chỉ cho dưới dạng bảng nên ước lượng bằng")
    v("   sai phân:   Mₖ ≈ max|Δᵏyᵢ|/hᵏ,   Δyᵢ = yᵢ₊₁ - yᵢ,   Δᵏyᵢ = Δᵏ⁻¹yᵢ₊₁ - Δᵏ⁻¹yᵢ   (các mốc thuộc [a; b])")
    cap = sorted({2, 4} | {q + 1 for n in ns for q, _, _ in chia_nhom(n, N)})
    v(f"      {'k':>4} {'max|Δᵏyᵢ|':>14} {'Mₖ ≈':>12}")
    nhieu = []
    for k in cap:
        t, M_ = Mk(k)
        if t is None: continue
        v(f"      {k:>4} {ss(t, 4):>14} {sg(lt(M_, 4), 4):>12}")
        if 0.5 * 2 ** k * float(np.max(dy)) > 0.5 * t: nhieu.append(k)
    if nhieu:
        v(f"   Với k = {', '.join(map(str, nhieu))}: sai phân bị ảnh hưởng mạnh bởi số làm tròn trong bảng nên Mₖ có thể lớn hơn thực tế.")
    v("")
    # ---- Điểm giữa
    v("2. Công thức điểm giữa")
    v("   Bảng chỉ có giá trị tại các mốc nên lấy mỗi đoạn dài 2h: [x₀; x₂], [x₂; x₄], ..., điểm giữa là x₁, x₃, ...")
    I, w = ap_dung_giua(y, h)
    s1 = fsum(y[1:N - N % 2:2])
    k = N - N % 2 - 1
    v(f"   σ₁ = y₁ + y₃ + ... + y{duoi(k)} = {T(s1)}")
    if N % 2:
        v(f"   N = {N} lẻ nên khoảng cuối [{ky(N - 1)}; {ky(N)}] dùng công thức hình thang:")
        v(f"   I* = 2hσ₁ + (h/2)(y{duoi(N - 1)} + y{duoi(N)}) = {T(I)}")
    else:
        v(f"   I* = 2h·σ₁ = 2·{sg(h, 8)}·{ng(s1, d)} = {T(I)}")
    D2, M2 = Mk(2)
    if N % 2 == 0:
        R = M2 * L * h ** 2 / 6
        v(f"   Sai số: |I - I*| ≤ M₂(b - a)(2h)²/24 = M₂(b - a)h²/6 ≈ {sg(lt(M2, 4))}·{sg(L, 8)}·{sg(h, 8)}²/6 ≈ {ss(R)}")
    else:
        R = M2 * ((N - 1) * h ** 3 / 6 + h ** 3 / 12)
        v(f"   Sai số: |I - I*| ≤ M₂[(N - 1)h³/6 + h³/12] ≈ {ss(R)}")
    ket("Điểm giữa", I, R, w, (lambda: ap_dung_giua(y[::2], 2 * h)[0]) if N % 4 == 0 else None, 2)
    # ---- Hình thang
    v("")
    v("3. Công thức hình thang")
    I, w, _ = ap_dung(y, h, 1)
    S = fsum(y[1:-1])
    v(f"   I* = (h/2)·(y₀ + 2y₁ + ... + 2y{duoi(N - 1)} + y{duoi(N)})")
    v(f"   y₀ + y{duoi(N)} = {T(y[0])} + {ng(y[-1], d)} = {T(y[0] + y[-1])};   y₁ + y₂ + ... + y{duoi(N - 1)} = {T(S)}")
    v(f"   I* = ({sg(h, 8)}/2)·[{T(y[0] + y[-1])} + 2·{ng(S, d)}] = {T(I)}")
    R = M2 * L * h ** 2 / 12
    v(f"   Sai số: |I - I*| ≤ M₂(b - a)h²/12 ≈ {sg(lt(M2, 4))}·{sg(L, 8)}·{sg(h, 8)}²/12 ≈ {ss(R)}")
    ket("Hình thang", I, R, w, (lambda: ap_dung(y[::2], 2 * h, 1)[0]) if N % 2 == 0 else None, 2)
    # ---- Simpson
    v("")
    v("4. Công thức Simpson")
    I, w, nhom = ap_dung(y, h, 2)
    D4, M4 = Mk(4)
    if N % 2 == 0:
        s2 = fsum(y[2:-1:2])
        v(f"   N = {N} chẵn nên dùng được:  I* = (h/3)·(y₀ + 4σ₁ + 2σ₂ + y{duoi(N)})")
        v(f"   σ₁ = y₁ + y₃ + ... + y{duoi(N - 1)} = {T(s1)};   σ₂ = " + (f"y₂ + y₄ + ... + y{duoi(N - 2)} = {T(s2)}" if N > 2 else "0"))
        v(f"   I* = ({sg(h, 8)}/3)·[{T(y[0] + y[-1])} + 4·{ng(s1, d)} + 2·{ng(s2, d)}] = {T(I)}")
        if M4 is not None:
            R = M4 * L * h ** 4 / 180
            v(f"   Sai số: |I - I*| ≤ M₄(b - a)h⁴/180 ≈ {sg(lt(M4, 4))}·{sg(L, 8)}·{sg(h, 8)}⁴/180 ≈ {ss(R)}")
        else: R = None
    else:
        v(f"   N = {N} lẻ: dùng Simpson trên {N - 3} khoảng đầu, 3 khoảng cuối dùng công thức Newton-Cotes n = 3 (quy tắc 3/8).")
        v(f"   I* = {T(I)}")
        R = None if M4 is None else M4 * ((N - 3) * h ** 5 / 180 + float(he_so_K(3)) * h ** 5)
        if R is not None: v(f"   Sai số: |I - I*| ≤ M₄(N - 3)h⁵/180 + K₃M₄h⁵ ≈ {ss(R)}   (K₃ như mục 5)")
    ket("Simpson", I, R, w, (lambda: ap_dung(y[::2], 2 * h, 2)[0]) if N % 4 == 0 else None, 4)
    # ---- Newton-Cotes
    v("")
    v("5. Công thức Newton-Cotes")
    v("   Trên n + 1 mốc liên tiếp x₀, ..., xₙ thay hàm bởi đa thức nội suy Lagrange, x = x₀ + th:")
    v("      ∫ y dx ≈ h·(H₀y₀ + H₁y₁ + ... + Hₙyₙ),    Hᵢ = ∫₀ⁿ ∏ (t - k)/(i - k) dt  (k = 0..n, k ≠ i)")
    v("      Tính chất: Hᵢ = Hₙ₋ᵢ,  H₀ + H₁ + ... + Hₙ = n.")
    v("   Chia [a; b] thành m nhóm, mỗi nhóm n khoảng (N = mn). Gọi Sᵢ là tổng các y ở vị trí thứ i của mọi nhóm:")
    v("      Sᵢ = yᵢ + yₙ₊ᵢ + y₂ₙ₊ᵢ + ... + y₍ₘ₋₁₎ₙ₊ᵢ,       I* = h·(H₀S₀ + H₁S₁ + ... + HₙSₙ)")
    v("   Sai số:  |I - I*| ≤ m·Kₙ·Mₙ₊₁·hⁿ⁺²,    Kₙ = 1/(n+1)!·∫₀ⁿ |t(t - 1)...(t - n)| dt")
    for z, n in enumerate(ns):
        v("")
        v(f"   {'abcdefghij'[z]}) n = {n}")
        I, w, nhom = ap_dung(y, h, n)
        phan, R, thieu = [], 0.0, False
        du = len(nhom) > 1
        if du:
            r, s, _ = nhom[1]
            v(f"      N = {N} không chia hết cho {n}: {N} = {nhom[0][2]}·{n} + {r}. Dùng n = {n} cho {nhom[0][2]} nhóm trên [{ky(0)}; {ky(s)}],")
            v(f"      {r} khoảng còn lại [{ky(s)}; {ky(N)}] dùng công thức với n = {r}.")
        else:
            v(f"      N = {N} = {nhom[0][2]}·{n} nên có m = {nhom[0][2]} nhóm.")
        for q, s, m in nhom:
            H = he_so_H(q)
            a_, c_ = mau_chung(H)
            v(f"      Hệ số (n = {q}): " + ";  ".join(f"H{duoi(i)} = {ps(t)}" for i, t in enumerate(H)))
            cc = ("" if c_.numerator == 1 else str(c_.numerator)) + "h" + ("" if c_.denominator == 1 else f"/{c_.denominator}")
            S = [fsum(y[s + i + j * q] for j in range(m)) for i in range(q + 1)]
            kS = "S" if s == 0 else "S'"
            v("      " + ";  ".join(f"{kS}{duoi(i)} = {T(t)}" for i, t in enumerate(S[:4]))
              + (";" if q > 3 else ""))
            if q > 3: v("      " + ";  ".join(f"{kS}{duoi(i + 4)} = {T(t)}" for i, t in enumerate(S[4:])))
            P = h * float(c_) * fsum(t * u for t, u in zip(a_, S))
            kI = "I*" if not du else "I*₁" if s == 0 else "I*₂"
            v(f"      {kI} = ({cc})·({' + '.join(('' if t == 1 else str(t)) + kS + duoi(i) for i, t in enumerate(a_))}) = {T(P)}".replace("+ -", "- "))
            phan.append(P)
            Dk, M_ = Mk(q + 1)
            if M_ is None: thieu = True
            else:
                K = float(he_so_K(q))
                R += m * K * M_ * h ** (q + 2)
                v(f"      K{duoi(q)} = {sg(K, 6)};   M{duoi(q + 1)} ≈ {sg(lt(M_, 4), 4)};   "
                  f"|I{'₁' if du and s == 0 else '₂' if du else ''} - {kI}| ≤ {m}·{sg(K, 6)}·{sg(lt(M_, 4), 4)}·{sg(h, 8)}{str(q + 2).translate(TREN)} ≈ {ss(m * K * M_ * h ** (q + 2))}")
        if du: v(f"      I* = I*₁ + I*₂ = {T(I)};   tổng sai số ≤ {ss(R) if not thieu else 'không ước lượng được'}")
        D.append("")
        ket(f"Newton-Cotes n = {n}", I, None if thieu else R, w,
            (lambda n=n: ap_dung(y[::2], 2 * h, n)[0]) if not du and N % 2 == 0 and (N // 2) % n == 0 else None, n + 1)
        if D[-1] == "": D.pop()
        else: D[-2:] = ["   " + D[-1]]
    # ---- Sai số
    v("")
    v("6. Đánh giá sai số")
    v("   a) Sai số công thức: đã tính ở từng mục trên, với Mₖ ước lượng ở mục 1.")
    v(f"   b) Sai số làm tròn. f cho với {cs} chữ số thập phân nên |δf| ≤ 0.5·{mu10(-cs)}" + ("." if la_f else
      f", kéo theo yᵢ có sai số δᵢ ≤ {ss(float(np.max(dy)))}."))
    v(f"      Với công thức I* = h·Σwᵢyᵢ:  r ≤ h·Σ|wᵢ|·δᵢ" + (f" = (b - a)·δf = {ss(lam_tron(ap_dung(y, h, 1)[1]))} (vì Σwᵢ = N, wᵢ > 0)." if la_f else "."))
    v("   c) Tổng hợp:  Δ = sai số công thức + sai số làm tròn.")
    v("")
    hd = f"   {'Công thức':<19} {'I*':>{d + 6}} {'sai số CT':>12} {'làm tròn':>12} {'Δ':>12} {'theo lưới phủ':>14}"
    v(hd)
    v("   " + "-" * (len(hd) - 3))
    for t, I, R, r, phu in KQ:
        v(f"   {t:<19} {T(I):>{d + 6}} {'-' if R is None else ss(R):>12} {ss(r):>12} {'-' if R is None else ss(R + r):>12} {'-' if phu is None else ss(phu, 2):>14}")
    if any(q[4] is None for q in KQ):
        v("   (Dấu - ở cột cuối: lưới bước 2h không chia đủ nhóm cho công thức đó nên không dùng được lưới phủ.)")
    v("")
    v("7. Kết luận")
    for t, I, R, r, phu in KQ:
        if R is None: v(f"      {t:<18}:  I ≈ {T(I)}")
        else:
            e = lt(R + r, 2)
            c = min(d, max(1, -floor(log10(e)) + 1))
            e = lt(R + r + 0.5 * 10.0 ** -c, 2)
            v(f"      {t:<18}:  I ≈ {tp(I, c)} ± {sg(e, 2) if e < 1e-3 else sg(e)}")
    co = [q for q in KQ if q[2] is not None]
    if co:
        tot = min(co, key=lambda q: q[2] + q[3])
        v(f"   Công thức hình thang và điểm giữa có sai số cỡ h²; Simpson và Newton-Cotes có cấp chính xác cao hơn.")
        v(f"   Kết quả có cận sai số nhỏ nhất: {tot[0]},  I ≈ {T(tot[1])}.")
    return D, KQ


# =====================================================================
#                       NHẬP DỮ LIỆU
# =====================================================================
def doc_file(ten):
    if ten.lower().endswith((".xlsx", ".xlsm")):
        try:
            from openpyxl import load_workbook
        except ImportError:
            raise LoiDe("Máy chưa có openpyxl để đọc .xlsx: chạy  pip install openpyxl")
        ws = load_workbook(ten, data_only=True).worksheets[0]
        dong = [[t for t in r if isinstance(t, (int, float)) and not isinstance(t, bool)] for r in ws.iter_rows(values_only=True)]
    else:
        dong = []
        with open(ten, encoding="utf-8-sig") as f:
            for s in f:
                try: dong.append([float(t) for t in re.split(r"[;,\s]+", s.strip()) if t])
                except ValueError: continue
    b = [(float(r[0]), float(r[1])) for r in dong if len(r) >= 2]
    if len(b) < 3: raise LoiDe("Không đọc được bảng số: cần cột 1 là x, cột 2 là f(x).")
    if len({t[0] for t in b}) < len(b): raise LoiDe("Có hai mốc x trùng nhau, kiểm tra lại dữ liệu.")
    return b


def file_du_lieu():
    ds = [f for f in sorted(os.listdir(".")) if f.lower().endswith((".xlsx", ".csv")) and not f.startswith(("~$", "dao_ham", "ket_qua"))]
    return sorted(ds, key=lambda f: "19" not in f)


def hoi(cau, md=None):
    while True:
        s = input(f"  {cau}" + (f" [Enter = {md}]" if md is not None else "") + ": ").strip()
        if s or md is not None: return s or str(md)


def hoi_bt(cau, bien, md=None):
    """Hỏi biểu thức, kiểm tra cú pháp ngay."""
    while True:
        s = hoi(cau, md)
        try:
            la_ = {c.id for c in ast.walk(doc(s)) if isinstance(c, ast.Name)} - set(bien) - set(_NS)
            if not la_: return s
            print("   ! Kí hiệu lạ: " + ", ".join(sorted(la_)))
        except SyntaxError:
            print("   ! Viết sai cú pháp. Nhân phải có dấu *, ví dụ 2*x, x*exp(-x).")
        except LoiDe as e:
            print(f"   ! Biểu thức {e}.")


def hoi_nguyen(cau, md):
    while True:
        try: return int(re.sub(r"^[xX]_?", "", hoi(cau, md)))
        except ValueError: print("   ! Cần một số nguyên, ví dụ 40 (tức là x40).")


def nhap_bang():
    ds = file_du_lieu()
    if ds: print("  File dữ liệu trong thư mục: " + ";  ".join(ds))
    while True:
        s = hoi("Tên file dữ liệu (hoặc 'tay' để nhập bằng tay)", ds[0] if ds else "tay").strip('"')
        if s != "tay":
            if os.path.exists(s): return doc_file(s), f"file {os.path.basename(s)}"
            print("   ! Không thấy file, hãy đặt file cùng thư mục với chương trình.")
            continue
        print("  Nhập mỗi dòng một cặp  x f(x) ; dòng trống để kết thúc.")
        b = []
        while True:
            t = input("    x f(x) = ").strip()
            if not t: break
            try:
                p, q = (float(u) for u in re.split(r"[;,\s]+", t))
                b.append((p, q))
            except ValueError: print("   ! Cần đúng hai số.")
        if len(b) >= 3 and len({t[0] for t in b}) == len(b): return b, "bảng số liệu"
        print("   ! Cần ít nhất 3 mốc khác nhau, nhập lại.")


def bang_co_san():
    ds = file_du_lieu()
    if ds and "19" in ds[0]: return doc_file(ds[0]), "bảng data câu 19"
    print("  Câu 28 cần file data câu 19.")
    b, _ = nhap_bang()
    return b, "bảng data câu 19"


def chay(ten, kq):
    D, _ = kq
    ten = re.sub(r"[^\w-]", "_", ten)
    van = "\n".join(([f"Câu {ten}."] if re.fullmatch(r"2[78][a-d]", ten) else []) + D)
    van = re.sub(r"\n{3,}", "\n\n", van)
    print("\n" + "=" * 100 + "\n" + van + "\n" + "=" * 100)
    with open(f"bai_lam_{ten}.txt", "w", encoding="utf-8") as f: f.write(van + "\n")
    print(f"Đã lưu bai_lam_{ten}.txt")


def giai_ten(ten):
    if ten in DE_HAM: return cau_ham(ten, DE_HAM[ten])
    if ten == "vd": return cau_bang(ten, dict(g="f", i0=0, i1=12, ns=[4, 5, 6]), VI_DU, "bảng ví dụ của slide")
    return cau_bang(ten, DE_BANG[ten], *bang_co_san())


def main():
    try: sys.stdout.reconfigure(encoding="utf-8")
    except Exception: pass
    co = list(DE_HAM) + list(DE_BANG) + ["vd"]
    if len(sys.argv) > 1:
        ds = list(DE_HAM) + list(DE_BANG) if sys.argv[1] == "tatca" else sys.argv[1:]
        for ten in ds:
            if ten not in co: sys.exit("Chọn: " + ", ".join(co) + " hoặc tatca")
            try: chay(ten, giai_ten(ten))
            except LoiDe as e: print(f"! {ten}: {e}")
        return
    while True:
        print("\nTÍNH GẦN ĐÚNG TÍCH PHÂN")
        print("  1) Hàm cho bằng công thức, cho sai số ε      (điểm giữa, hình thang, Simpson)")
        print("  2) Hàm cho bằng bảng số liệu                 (điểm giữa, hình thang, Simpson, Newton-Cotes)")
        print("  hoặc gõ tên đề có sẵn: " + ", ".join(co))
        c = hoi("Chọn", 1)
        try:
            if c in co: chay(c, giai_ten(c))
            elif c == "1":
                f = hoi_bt("Hàm f(x)", ["x"])
                de = dict(f=f, a=hoi_bt("Cận dưới a", []), b=hoi_bt("Cận trên b", []), eps=hoi_bt("Sai số ε (ví dụ 10^(-5) hoặc 0.5*10^(-5))", [], "10^(-5)"))
                chay(hoi("Tên bài (đặt tên file)", "moi"), cau_ham("", de))
            elif c == "2":
                b, nguon = nhap_bang()
                b = sorted(b)
                print(f"  Bảng có {len(b)} mốc: x0 = {b[0][0]:g}, ..., x{len(b) - 1} = {b[-1][0]:g}")
                de = dict(g=hoi_bt("Biểu thức dưới dấu tích phân, viết theo x và f (ví dụ: f  hoặc  x*f + sqrt(x))", ["x", "f"], "f"),
                          i0=hoi_nguyen("a là mốc thứ mấy (0 tức là x0)", 0), i1=hoi_nguyen("b là mốc thứ mấy", len(b) - 1))
                de["ns"] = [int(t) for t in re.findall(r"\d+", hoi("Các n của Newton-Cotes", "4,5,6"))]
                chay(hoi("Tên bài (đặt tên file)", "moi"), cau_bang("", de, b, nguon))
            else: print("   ! Gõ 1, 2 hoặc tên đề có sẵn.")
        except LoiDe as e:
            print(f"   ! {e}")
        if hoi("Giải bài khác? (y/n)", "n").lower() != "y": break


if __name__ == "__main__":
    main()
