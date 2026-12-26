# -*- coding: utf-8 -*-
"""
BÀI TOÁN TRỊ RIÊNG - CÁCH LÀM THEO SÁCH (mục 6.3: sai phân + định thức)

    Dạng sách:  -[p u']' + q u = λ r u      (λ > 0)
    Dạng đề  :   [p u']' - q u = λ r u      (λ < 0, bằng -λ của sách)
    u(a) = u(b) = 0

CÁC BƯỚC
    1. Lập lưới                    2. Lập hệ sai phân (20)
    3. Giải Δ(λ) = 0 (21) tìm λ    4. Chọn y_1 = 1, tính dần ra hàm riêng
    5. Kiểm tra và đánh giá sai số

CHẠY
    python tri_rieng_theo_sach.py          -> hỏi từng dữ liệu
    python tri_rieng_theo_sach.py a        -> đề có sẵn: a, b, c (Câu 41), cau3, vd6 (Ví dụ 6)
CHỌN HÀM RIÊNG CẦN IN:  all = tất cả;  3 = ba hàm đầu;  1,m = gần 0 nhất và trội nhất
CUỐI CHƯƠNG TRÌNH in "BÀI LÀM ĐỂ CHÉP" (bản gọn để viết vào giấy thi)
KẾT QUẢ LƯU:  bai_lam_<tên>.txt (bản gọn),  sach_<tên>.txt (bản đầy đủ),  sach_<tên>.csv (đủ mọi hàm riêng),  sach_<tên>.png
CẦN: numpy (bắt buộc), matplotlib (chỉ để vẽ)
"""
import re
import sys
import numpy as np

P40, Q40 = "x^2 + 1", "4*x^4 - 4*x^2 + 5"
DE = {   # dang: "de" = [pu']'-qu = λru ;  "sach" = -[pu']'+qu = λru
    "a": dict(p=P40, q=Q40, r="1 + cos(x)^2", a=0, b=3, h=0.1, k="3", dang="de"),
    "b": dict(p=P40, q=Q40, r="x^2 + x + 1", a=0, b=3, h=0.1, k="3", dang="de"),
    "c": dict(p=P40, q=Q40, r="ln(x^2 + 3)", a=0, b=3, h=0.1, k="3", dang="de"),
    "cau3": dict(p="x^2 + 1", q="1 + cos(x)^2", r="ln(1 + x^2)", a=1, b=4, h=0.05, k="all", dang="de",
                 mo_dau="Vì (x² + 1)' = 2x nên (x² + 1)u'' + 2xu' = [(x² + 1)u']'. "
                        "Phương trình có dạng [p u']' - q u = λ r u."),
    "vd6": dict(p="1", q="0", r="1 + x", a=0, b=1, h=1 / 3, k="2", dang="sach"),
}
CO_CHU_THICH = True      # False: chỉ in bảng, bỏ chú thích và công thức
SO_COT = 6               # số hàm riêng trên mỗi bảng
NS = {k: getattr(np, k) for k in ("exp", "sin", "cos", "tan", "log", "sqrt", "pi", "e", "abs")}
NS["ln"] = np.log


def ham(s):
    ma = compile(s.replace("^", "**"), "<ham>", "eval")
    return lambda x: float(eval(ma, {"__builtins__": {}}, {**NS, "x": x}))


# ------------------------------- TÍNH TOÁN ---------------------------------
def lap_he(p, q, r, a, b, N):
    """Bước 1, 2: lưới x và các hệ số a_i (i = 1..N), d_i, f_i (i = 1..N-1)."""
    h = (b - a) / N
    x = a + h * np.arange(N + 1)
    ai = np.array([p(t - h / 2) for t in x[1:]])
    d = np.array([q(t) for t in x[1:N]])
    f = np.array([r(t) for t in x[1:N]])
    if ai.min() <= 0 or f.min() <= 0:
        raise ValueError("Cần p(x) > 0 và r(x) > 0 trên [a, b].")
    return h, x, ai, d, f


def dem_nghiem(mu, g, hf, ai):
    """Số nghiệm của Δ = 0 nhỏ hơn mu = số tỉ số R_k = Δ_k/Δ_(k-1) âm."""
    dem, R = 0, 1.0
    for k in range(len(g)):
        R = g[k] - mu * hf[k] - (ai[k] ** 2 / R if k else 0.0)
        if R == 0:
            R = 1e-300
        dem += R < 0
    return dem


def tim_mu(k, g, hf, ai, lo, hi, nhat_ky=None):
    """Bước 3: nghiệm thứ k của Δ(mu) = 0 bằng chia đôi khoảng [lo, hi]."""
    while True:
        m = (lo + hi) / 2
        if not lo < m < hi:
            return m
        n = dem_nghiem(m, g, hf, ai)
        if nhat_ky is not None:
            nhat_ky.append((lo, hi, m, n))
        if n >= k:
            hi = m
        else:
            lo = m


def moi_mu(h, ai, d, f, cac_k=None, nhat_ky=None):
    """Các nghiệm mu_k; g_i = a_i + a_(i+1) + h^2 d_i nên b_i = g_i - mu h^2 f_i."""
    g, hf = ai[:-1] + ai[1:] + h**2 * d, h**2 * f
    ben = np.concatenate(([0], ai[1:-1])) + np.concatenate((ai[1:-1], [0]))
    lo, hi = float(np.min((g - ben) / hf)), float(np.max((g + ben) / hf))   # khoảng chứa mọi nghiệm
    rong = 1e-6 * max(1.0, hi - lo)
    lo, hi = min(0.0, lo - rong), hi + rong
    cac_k = cac_k or range(1, len(g) + 1)
    return np.array([tim_mu(k, g, hf, ai, lo, hi, nhat_ky if k == 1 else None) for k in cac_k]), g, hf


def ham_rieng(mu, g, hf, ai):
    """Bước 4: y_0 = 0, y_1 = 1, y_(i+1) = (b_i y_i - a_i y_(i-1))/a_(i+1)."""
    N = len(ai)
    y = np.zeros(N + 1)
    y[1] = 1.0
    for i in range(1, N):
        y[i + 1] = ((g[i - 1] - mu * hf[i - 1]) * y[i] - ai[i - 1] * y[i - 1]) / ai[i]
    return y


def chon(k, m):
    """'all' -> 1..m;  '3' -> 1, 2, 3;  '1,m' -> 1 và m."""
    k = str(k).replace(" ", "").lower()
    if k == "all":
        return list(range(1, m + 1))
    if "," in k or k == "m":
        cs = [m if t == "m" else int(t) for t in k.split(",") if t]
    else:
        cs = list(range(1, min(int(float(k)), m) + 1))
    if not cs or min(cs) < 1 or max(cs) > m:
        raise ValueError(f"Chỉ số phải nằm trong 1..{m}")
    return list(dict.fromkeys(cs))


# ------------------------- BÀI LÀM GỌN ĐỂ CHÉP ----------------------------
def duoi(n):
    """Số viết nhỏ phía dưới: 12 -> ₁₂."""
    return str(n).translate(str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉"))


def dep(bt):
    """x^2 -> x², 4*x -> 4x cho giống chữ viết tay."""
    bt = bt.replace("**", "^")
    bt = re.sub(r"\^(\d+)", lambda t: t.group(1).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")), bt)
    bt = re.sub(r"\b(sin|cos|tan)\(x\)([⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r"\1\2x", bt)
    return bt.replace("*", "·").replace("·x", "x").replace("·(", "(")


def bai_lam(de, N, h, x, ai, d, f, g, hf, mu, dau, Y, Z, lon, cot, gan, troi):
    """Trả về các dòng của bài làm gọn, số liệu lấy từ kết quả đã tính."""
    m, D = N - 1, []
    v = D.append
    F = lambda t: f"{t:.6f}"
    a, b, L = de["a"], de["b"], "μ" if dau < 0 else "λ"
    yN = "y" + duoi(N)
    v("Bài làm")
    v("")
    if de.get("mo_dau"):
        v(de["mo_dau"])
    v(f"Xét p(x) = {dep(de['p'])},  q(x) = {dep(de['q'])},  r(x) = {dep(de['r'])}  trên [{a:g}; {b:g}],")
    v(f"với điều kiện biên u({a:g}) = u({b:g}) = 0.")
    v(f"Trên [{a:g}; {b:g}] ta có p > 0, " + ("q ≥ 0, " if d.min() >= 0 else "") + "r > 0.")
    if dau < 0:
        v("Đổi dấu hai vế của phương trình và đặt μ = -λ, ta được:")
    else:
        v("Phương trình có dạng:")
    v(f"      -[p u']' + q u = {L} r u,     u({a:g}) = u({b:g}) = 0")
    v("")
    v("1. Bài toán sai phân")
    v(f"   Bước lưới h = {h:.6g},  N = ({b:g} - {a:g})/{h:.6g} = {N},  xᵢ = {f'{a:g} + ' if a else ''}{h:.6g}i  (i = 0, 1, ..., {N}).")
    v("   Đặt  aᵢ = p(xᵢ - h/2),   dᵢ = q(xᵢ),   fᵢ = r(xᵢ).")
    v("   Dùng sai phân trung tâm rồi nhân với h², ta được hệ:")
    v(f"      -aᵢ yᵢ₋₁ + bᵢ yᵢ - aᵢ₊₁ yᵢ₊₁ = 0,   i = 1{', ...' if m > 2 else ''}, {m};     y₀ = {yN} = 0")
    v(f"      với  bᵢ = aᵢ + aᵢ₊₁ + h²(dᵢ - {L} fᵢ)")
    v(f"   Tại i = 1 (x₁ = {x[1]:.6g}):")
    v(f"      a₁ = p({x[1] - h / 2:.6g}) = {F(ai[0])};   a₂ = p({x[1] + h / 2:.6g}) = {F(ai[1])};"
      f"   d₁ = {F(d[0])};   f₁ = {F(f[0])}")
    v(f"      b₁ = {F(ai[0])} + {F(ai[1])} + {h**2:.6g}({F(d[0])} - {F(f[0])}{L}) = {F(g[0])} - {F(hf[0])}{L}")
    v("   Tính tương tự với các i còn lại, hệ trở thành:")
    for i in range(m):
        if m > 5 and 2 <= i < m - 1:
            if i == 2:
                v("      ................................................")
            continue
        t = "      " if i == 0 else f"      -{F(ai[i])}y{duoi(i)} + "
        t += f"({F(g[i])} - {F(hf[i])}{L})y{duoi(i + 1)}"
        v(t + ("" if i == m - 1 else f" - {F(ai[i + 1])}y{duoi(i + 2)}") + " = 0")
    v("")
    v("2. Tìm trị riêng")
    v(f"   Đây là hệ thuần nhất {m} phương trình, {m} ẩn. Hệ có nghiệm khác 0 khi và chỉ khi")
    v(f"   định thức của hệ bằng 0:   Δ{duoi(m)}({L}) = 0,  trong đó:")
    v("      Δ₀ = 1,   Δ₁ = b₁,   Δₖ = bₖ Δₖ₋₁ - aₖ² Δₖ₋₂   (k ≥ 2)")
    if m == 2:
        A2, A1, A0 = hf[0] * hf[1], -(hf[0] * g[1] + hf[1] * g[0]), g[0] * g[1] - ai[1] ** 2
        v(f"      Δ₂ = {A2:.6g}{L}² {'-' if A1 < 0 else '+'} {abs(A1):.6g}{L} {'-' if A0 < 0 else '+'} {abs(A0):.6g} = 0")
        v("   Giải phương trình bậc hai, ta được:")
    else:
        v(f"   Giải phương trình bậc {m} này bằng máy tính (phương pháp chia đôi)"
          + (", rồi lấy λ = -μ:" if dau < 0 else ", ta được:"))
    hien = sorted(set([1, 2, 3, m] + list(cot)) & set(range(1, m + 1)))
    v("      " + ";   ".join(("...;   " if j and hien[j - 1] != k - 1 else "") + f"λ{duoi(k)} ≈ {dau * mu[k - 1]:.4f}"
                           for j, k in enumerate(hien)))
    v(f"   Trị riêng gần 0 nhất là λ{duoi(gan)}, trị riêng trội nhất (|λ| lớn nhất) là λ{duoi(troi)}.")
    v("")
    v("3. Tìm hàm riêng")
    v(f"   Với mỗi trị riêng, thay {L} vào hệ, chọn y₁ = 1 (và y₀ = 0) rồi tính lần lượt:")
    v("      yᵢ₊₁ = (bᵢ yᵢ - aᵢ yᵢ₋₁)/aᵢ₊₁")
    k0 = cot[0]
    b1 = g[0] - mu[k0 - 1] * hf[0]
    v(f"   Với λ{duoi(k0)} ≈ {dau * mu[k0 - 1]:.4f}" + (f" (μ ≈ {mu[k0 - 1]:.4f})" if dau < 0 else "") + ":")
    v(f"      b₁ = {F(g[0])} - {F(hf[0])}·{F(mu[k0 - 1])} = {F(b1)};   y₂ = b₁/a₂ = {F(Y[2, k0 - 1])};  ...")
    lon_qua = max(lon[k - 1] for k in cot) > 1e4
    W = Z if lon_qua else Y
    v("   Kết quả" + (" (mỗi cột đã chia cho max|y| cho gọn)" if lon_qua else "") + ":")
    v("")
    dau_cot = f"{'i':>7} {'xᵢ':>8}" + "".join(f"{'yᵢ ứng với λ' + duoi(k):>18}" for k in cot)
    v(dau_cot)
    v("   " + "-" * (len(dau_cot) - 3))
    if N <= 12:
        hang = list(range(N + 1))
    else:
        buoc = max(1, round(N / 10))
        cuoi = N - 12 if max(cot) > m // 3 else N - 2       # hàm dao động nhanh: in liền các dòng cuối
        hang = sorted(set([0, 1, 2, 3] + list(range(0, N, buoc)) + list(range(max(cuoi, 0), N + 1))))
    for j, i in enumerate(hang):
        if j and i - hang[j - 1] > 1 and hang[j - 1] == 3:
            v(f"{'...':>7}")
        v(f"{i:>7} {x[i]:>8.4g}" + "".join(f"{round(W[i, k - 1], 6) + 0.0:>18.6f}" for k in cot))
    v("")
    v("4. Kết luận")
    for k in cot:
        ghi = [t for t, c in (("gần 0 nhất", k == gan), ("trội nhất", k == troi)) if c]
        v(f"   λ{duoi(k)} ≈ {dau * mu[k - 1]:.4f}" + (f" ({', '.join(ghi)})" if ghi else "")
          + f": hàm riêng tương ứng là cột λ{duoi(k)} của bảng trên.")
    if m > 6 and m in cot:
        v(f"   λ{duoi(m)} là trị riêng của hệ sai phân với h = {h:.6g}, giá trị này thay đổi khi đổi h.")
    v("   Mỗi hàm riêng xác định sai khác một hằng số nhân khác 0.")
    return D


# ------------------------------ IN LỜI GIẢI --------------------------------
def giai(ten, de):
    dong = []

    def out(s=""):
        print(s)
        dong.append(s)

    def chu_thich(khoi):
        if CO_CHU_THICH:
            for s in khoi.strip("\n").split("\n"):
                out(("  | " + s).rstrip())
            out()

    p, q, r = ham(de["p"]), ham(de["q"]), ham(de["r"])
    a, b = de["a"], de["b"]
    N = int(round((b - a) / de["h"]))
    h, x, ai, d, f = lap_he(p, q, r, a, b, N)
    m = N - 1
    CS = chon(de["k"], m)
    tat_ca = len(CS) == m and m > 3
    dau = -1 if de["dang"] == "de" else 1
    L = "μ" if dau < 0 else "λ"
    fx = lambda v: f"{v:.6f}"

    out("=" * 78)
    out(f"BÀI {ten}:  " + ("[p u']' - q u = λ r u" if dau < 0 else "-[p u']' + q u = λ r u")
        + f",   u({a:g}) = u({b:g}) = 0,   h = {h:.6g}")
    out(f"  p(x) = {de['p']};   q(x) = {de['q']};   r(x) = {de['r']}")
    out("=" * 78)
    if dau < 0:
        out("Đề có dạng [p u']' - q u = λ r u. Đổi dấu hai vế và đặt μ = -λ, được dạng (4) của sách:")
        out("     -[p u']' + q u = μ r u")
        out("Tìm μ trước, sau đó λ = -μ. Hàm riêng không thay đổi.")
    if d.min() < 0:
        out("CHÚ Ý: q(x) < 0 tại một số điểm nên giả thiết q >= 0 của sách không thỏa mãn.")

    # ---- Bước 1
    out(f"\nBƯỚC 1. LƯỚI:  N = {N},  x_i = {a:g} + {h:.6g}·i,  y_0 = y_{N} = 0,  còn {m} ẩn y_1, ..., y_{m}")
    chu_thich("""
KÍ HIỆU
  h : bước lưới;   N : số khoảng chia;   x_i : nút lưới thứ i
  y_i : giá trị gần đúng của u(x_i)
CÔNG THỨC
  N = (b - a)/h,    x_i = a + i·h  (i = 0..N)""")

    # ---- Bước 2
    mu, g, hf = moi_mu(h, ai, d, f, nhat_ky=(chia_doi := []))
    lam = dau * mu
    out("BƯỚC 2. HỆ SAI PHÂN (20)")
    chu_thich(f"""
KÍ HIỆU
  a_i : giá trị p tại điểm giữa x_(i-1) và x_i;    d_i = q(x_i);    f_i = r(x_i)
  g_i : phần không chứa {L} trong hệ số của y_i
PHƯƠNG PHÁP: thay đạo hàm bằng sai phân trung tâm bước h/2, áp dụng hai lần
  [p u']'_i ≈ [a_(i+1)(y_(i+1) - y_i) - a_i(y_i - y_(i-1))] / h^2
  Thay vào phương trình tại x_i rồi nhân h^2:
  -a_i y_(i-1) + b_i y_i - a_(i+1) y_(i+1) = 0,    i = 1..{m}
CÔNG THỨC
  a_i = p(x_i - h/2),    g_i = a_i + a_(i+1) + h^2 d_i,    b_i = g_i - {L} h^2 f_i
THAY SỐ MẪU (i = 1, x_1 = {x[1]:.6g})
  a_1 = p({x[1] - h / 2:.6g}) = {fx(ai[0])},    a_2 = p({x[1] + h / 2:.6g}) = {fx(ai[1])}
  d_1 = {fx(d[0])},    f_1 = {fx(f[0])}
  g_1 = {fx(ai[0])} + {fx(ai[1])} + {h**2:.6g}·{fx(d[0])} = {fx(g[0])}
  b_1 = {fx(g[0])} - {h**2:.6g}·{fx(f[0])}·{L} = {fx(g[0])} - {fx(hf[0])}{L}""")
    hd = f"{'i':>4} {'x_i':>8} {'a_i':>11} {'a_i+1':>11} {'d_i':>11} {'f_i':>10} {'g_i':>11} {'h^2 f_i':>10}"
    out(hd)
    out("-" * len(hd))
    for i in range(m):
        out(f"{i + 1:>4} {x[i + 1]:>8.4f} {fx(ai[i]):>11} {fx(ai[i + 1]):>11} {fx(d[i]):>11}"
            f" {fx(f[i]):>10} {fx(g[i]):>11} {fx(hf[i]):>10}")
    out("\n  Hệ phương trình:")
    for i in range(m):
        if m > 6 and 3 <= i < m - 1:
            if i == 3:
                out("     ...")
            continue
        s = "" if i == 0 else f"-{fx(ai[i])} y_{i} + "
        s += f"({fx(g[i])} - {fx(hf[i])}{L}) y_{i + 1}"
        s += "" if i == m - 1 else f" - {fx(ai[i + 1])} y_{i + 2}"
        out(f"     {s} = 0")

    # ---- Bước 3
    out(f"\nBƯỚC 3. TÌM TRỊ RIÊNG TỪ PHƯƠNG TRÌNH ĐẶC TRƯNG  Δ_{m}({L}) = 0   (21)")
    mu1 = mu[0]
    b_ = g - mu1 * hf
    chu_thich(f"""
PHƯƠNG PHÁP
  Hệ ở Bước 2 thuần nhất (vế phải bằng 0) nên luôn có nghiệm y = 0.
  Nó có nghiệm KHÁC 0  <=>  định thức của hệ bằng 0:   Δ_{m}({L}) = 0
KÍ HIỆU
  Δ_k : định thức của k phương trình đầu với k ẩn đầu
CÔNG THỨC (khai triển định thức ba đường chéo theo hàng cuối)
  Δ_0 = 1,    Δ_1 = b_1,    Δ_k = b_k Δ_(k-1) - (a_k)^2 Δ_(k-2),    k = 2..{m}""")
    if m <= 4:
        D2, D1 = np.poly1d([1.0]), np.poly1d([-hf[0], g[0]])
        for k in range(1, m):
            D2, D1 = D1, np.poly1d([-hf[k], g[k]]) * D1 - ai[k] ** 2 * D2
        ve = "".join((" + " if c >= 0 else " - ") + f"{abs(c):.6g}" + ("" if j == 0 else L if j == 1 else f"{L}^{j}")
                     for j, c in zip(range(m, -1, -1), D1.coeffs))
        out(f"  Khai triển ra:  Δ_{m}({L}) =" + (ve[2:] if ve.startswith(" + ") else ve) + " = 0")
        out("  Giải phương trình này được các trị riêng ở bảng dưới.")
    else:
        chu_thich(f"""
GIẢI Δ_{m}({L}) = 0 (đa thức bậc {m}) BẰNG MÁY TÍNH: phương pháp chia đôi
  Không khai triển đa thức vì số rất lớn; dùng tỉ số R_k = Δ_k/Δ_(k-1):
     R_1 = b_1,    R_k = b_k - (a_k)^2 / R_(k-1)
  Tính chất: số các R_k ÂM = số nghiệm của Δ_{m} nhỏ hơn giá trị {L} đang xét.
  Tìm nghiệm thứ k: lấy c = (đầu trái + đầu phải)/2 rồi đếm số R_k âm tại {L} = c
     đếm >= k -> nghiệm nằm bên trái c;      đếm < k -> nghiệm nằm bên phải c
  Lặp đến khi khoảng nhỏ hết mức máy tính được.""")
        out(f"  Chia đôi tìm nghiệm thứ 1 ({L}_1):")
        hd = f"{'lần':>5} {'đầu trái':>16} {'đầu phải':>16} {'c':>16} {'số R_k âm':>10}  chọn nửa"
        out(hd)
        out("-" * len(hd))
        for z, (lo, hi, c, n) in enumerate(chia_doi):
            if 10 <= z < len(chia_doi) - 1:
                if z == 10:
                    out(f"{'...':>5}")
                continue
            out(f"{z + 1:>5} {lo:>16.8f} {hi:>16.8f} {c:>16.8f} {n:>10}  {'trái' if n >= 1 else 'phải'}")
        R1, R2 = b_[0], b_[1] - ai[1] ** 2 / b_[0]
        out()
        chu_thich(f"""
THAY SỐ MẪU tại {L} = {fx(mu1)}
  R_1 = b_1 = {fx(g[0])} - {fx(hf[0])}·{fx(mu1)} = {fx(R1)}
  R_2 = b_2 - (a_2)^2/R_1 = {fx(b_[1])} - {fx(ai[1])}^2/{fx(R1)} = {fx(R2)}""")
    out(f"\n  Toàn bộ {m} trị riêng" + (" (λ = -μ)" if dau < 0 else "") + ":")
    for k in range(0, m, 3):
        out("  " + "".join(f"λ{j + 1:<2} = {lam[j]:>13.6f}    " for j in range(k, min(k + 3, m))).rstrip())
    gan, troi = int(np.argmin(np.abs(mu))) + 1, int(np.argmax(np.abs(mu))) + 1
    out(f"  Gần 0 nhất (|λ| nhỏ nhất): λ{gan};     trội nhất (|λ| lớn nhất): λ{troi}")

    # ---- Bước 4
    Y = np.column_stack([ham_rieng(v, g, hf, ai) for v in mu])
    lon = np.max(np.abs(Y), axis=0)
    lech = np.abs(Y[N]) / lon
    Y[N] = 0.0
    Z = Y / lon
    k0 = CS[0]
    v0 = mu[k0 - 1]
    b1, b2 = g[0] - v0 * hf[0], g[1] - v0 * hf[1]
    out("\nBƯỚC 4. HÀM RIÊNG")
    chu_thich(f"""
KÍ HIỆU:  mỗi cột y_i dưới đây là giá trị tại x_i của hàm riêng ứng với λ ghi trên đầu cột
PHƯƠNG PHÁP
  Khi Δ_{m} = 0, hệ thừa một phương trình nên được chọn trước một ẩn: chọn y_1 = 1.
  Phương trình thứ i cho y_(i+1) theo y_i và y_(i-1), tính lần lượt từ trái sang phải.
CÔNG THỨC
  y_0 = 0,    y_1 = 1,    y_(i+1) = (b_i y_i - a_i y_(i-1)) / a_(i+1),    i = 1..{m - 1}
THAY SỐ MẪU (λ{k0} = {fx(lam[k0 - 1])}{f", μ = {fx(v0)}" if dau < 0 else ""})
  b_1 = {fx(g[0])} - {fx(hf[0])}·{fx(v0)} = {fx(b1)}
  y_2 = (b_1·1 - a_1·0)/a_2 = {fx(b1)}/{fx(ai[1])} = {fx(Y[2, k0 - 1])}"""
              + (f"""
  b_2 = {fx(g[1])} - {fx(hf[1])}·{fx(v0)} = {fx(b2)}
  y_3 = (b_2·y_2 - a_2·y_1)/a_3 = ({fx(b2)}·{fx(Y[2, k0 - 1])} - {fx(ai[1])}·1)/{fx(ai[2])} = {fx(Y[3, k0 - 1])}"""
                 if m > 2 else ""))

    def bang(cot, W):
        out(" " * 13 + "".join(f"{f'λ{k}={lam[k - 1]:.4f}':>16}" for k in cot))
        hd = f"{'i':>4} {'x_i':>8}" + "".join(f"{'y_i':>16}" for _ in cot)
        out(hd)
        out("-" * len(hd))
        for i in range(N + 1):
            out(f"{i:>4} {x[i]:>8.4f}" + "".join(
                f"{v:>16.6f}" if abs(v) < 1e7 else f"{v:>16.6e}"
                for v in (round(W[i, k - 1], 6) + 0.0 for k in cot)))

    chinh = [gan, troi] if tat_ca else CS
    for j in range(0, len(chinh), SO_COT):
        cot = chinh[j:j + SO_COT]
        out("  Bảng 4a. Chọn y_1 = 1 (cách của sách):")
        bang(cot, Y)
        out("\n  Bảng 4b. Chia cho max|y| để số gọn hơn (nhân hệ số nên vẫn là hàm riêng đó):")
        bang(cot, Z)
        out()
    if tat_ca:
        out(f"  Bảng 4c. Toàn bộ {m} hàm riêng, đã chia cho max|y|:")
        for j in range(0, m, SO_COT):
            bang(CS[j:j + SO_COT], Z)
            out()

    # ---- Bước 5
    out("BƯỚC 5. KIỂM TRA VÀ SAI SỐ")
    chu_thich(f"""
KÍ HIỆU
  |y_{N}|/max|y| : tính tiếp công thức Bước 4 đến i = {m} phải ra y_{N} = 0 (điều kiện biên phải)
  đổi dấu : số lần hàm riêng đổi dấu trong (a, b); lý thuyết: hàm thứ k đổi dấu k - 1 lần""")
    tot = max(1, m // 3)
    for k in CS:
        if tat_ca and k > tot:
            break
        w = Z[1:N, k - 1]
        w = w[np.abs(w) > 1e-12]
        out(f"  λ{k}: |y_{N}|/max|y| = {lech[k - 1]:.1e};   đổi dấu {int(np.sum(w[:-1] * w[1:] < 0))} lần"
            f" (lý thuyết {k - 1})")
    out(f"  Lớn nhất trên cả {m} hàm riêng: |y_{N}|/max|y| = {lech.max():.1e}")
    ks = [k for k in CS if k <= tot]
    if ks:
        l2, l4 = (dau * moi_mu(*(lambda t: (t[0], *t[2:]))(lap_he(p, q, r, a, b, N * n)), cac_k=ks)[0] for n in (2, 4))
        out("\n  Sai số do lưới (tính lại với h/2 và h/4):")
        e1, e2 = lam[ks[0] - 1] - l2[0], l2[0] - l4[0]
        chu_thich(f"""
CÔNG THỨC
  bậc s = log2( |λ(h) - λ(h/2)| / |λ(h/2) - λ(h/4)| )      (lý thuyết: 2 vì sai số O(h^2))
  λ* = (4 λ(h/4) - λ(h/2))/3  (ngoại suy Richardson, xem như giá trị đúng nhất)
  sai số = |λ(h) - λ*|/|λ*|·100%
THAY SỐ MẪU (λ{ks[0]})
  s = log2( {abs(e1):.6f} / {abs(e2):.6f} ) = {np.log2(abs(e1 / e2)):.2f}
  λ* = (4·({fx(l4[0])}) - ({fx(l2[0])}))/3 = {fx((4 * l4[0] - l2[0]) / 3)}""")
        hd = f"{'k':>4} {'λ(h)':>13} {'λ(h/2)':>13} {'λ(h/4)':>13} {'bậc s':>6} {'λ*':>12} {'sai số':>9}"
        out(hd)
        out("-" * len(hd))
        for j, k in enumerate(ks):
            ns = (4 * l4[j] - l2[j]) / 3
            out(f"{k:>4} {lam[k - 1]:>13.6f} {l2[j]:>13.6f} {l4[j]:>13.6f}"
                f" {np.log2(abs((lam[k - 1] - l2[j]) / (l2[j] - l4[j]))):>6.2f} {ns:>12.4f}"
                f" {abs((lam[k - 1] - ns) / ns) * 100:>8.2f}%")
    if max(CS) > tot:
        out(f"  Chú ý: các λ bậc cao (nhất là λ{m}) chỉ là trị riêng của hệ sai phân với h này;"
            " chia nhỏ h thì chúng thay đổi nhiều.")

    out("\nKẾT LUẬN:  " + ";  ".join(f"λ{k} ≈ {lam[k - 1]:.4f}" for k in (chinh if len(chinh) <= 6 else chinh[:6])))
    out(f"  Gần 0 nhất: λ{gan} = {fx(lam[gan - 1])};    trội nhất: λ{troi} = {fx(lam[troi - 1])}")
    out("  Hàm riêng tương ứng: các cột ở Bước 4.")

    with open(f"sach_{ten}.txt", "w", encoding="utf-8") as tep:
        tep.write("\n".join(dong) + "\n")
    np.savetxt(f"sach_{ten}.csv", np.column_stack([x, Z]), delimiter=",", fmt="%.10g", comments="",
               header="x," + ",".join(f"y{k}" for k in range(1, m + 1)))
    print(f"\nĐã lưu sach_{ten}.txt và sach_{ten}.csv")
    BL = bai_lam(de, N, h, x, ai, d, f, g, hf, mu, dau, Y, Z, lon, chinh[:4], gan, troi)
    print("\n" + "#" * 78)
    print("#  BÀI LÀM ĐỂ CHÉP  (bản gọn, số liệu lấy từ kết quả ở trên)")
    print("#" * 78 + "\n")
    print("\n".join(BL))
    print("\n" + "-" * 78)
    print("SOÁT LẠI TRƯỚC KHI NỘP (không chép phần này)")
    if dau < 0:
        print(f"  [ ] Đã đổi từ μ về λ = -μ:  λ1 = {fx(lam[0])}, không phải {fx(mu[0])}")
    print("  [ ] p, q, r, a, b, h và điều kiện biên đúng với đề")
    print("  [ ] Tự giải thích được vì sao p > 0, q >= 0, r > 0 trên cả đoạn (code chỉ thử tại các nút)")
    print("  [ ] Có câu: hệ có nghiệm khác 0 <=> định thức bằng 0")
    print("  [ ] Có ghi: chọn y1 = 1")
    print("  [ ] Kết luận ghi rõ λ nào đi với hàm riêng nào")
    print("-" * 78)
    with open(f"bai_lam_{ten}.txt", "w", encoding="utf-8") as tep:
        tep.write("\n".join(BL) + "\n")
    print(f"Đã lưu bai_lam_{ten}.txt")
    ve_do_thi(ten, x, Z, lam, CS if len(CS) <= 4 else list(dict.fromkeys([1, 2, 3, m])), h)
    return lam, Y


def ve_do_thi(ten, x, Z, lam, cot, h):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("(Chưa có matplotlib nên không vẽ: pip install matplotlib)")
        return
    fig, axs = plt.subplots(len(cot), 1, sharex=True, squeeze=False, figsize=(7, 2.1 * len(cot) + 0.6))
    for ax, k in zip(axs[:, 0], cot):
        ax.plot(x, Z[:, k - 1], color="#2a78d6", marker="o", ms=3, lw=1.6)
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_title(f"$\\lambda_{{{k}}}$ = {lam[k - 1]:.4f}", loc="right", fontsize=11)
        ax.set_ylabel("y")
        ax.grid(alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0, 0].set_title(f"Hàm riêng, bài {ten} (h = {h:.4g})", loc="left", fontsize=11)
    axs[-1, 0].set_xlabel("x")
    fig.tight_layout()
    fig.savefig(f"sach_{ten}.png", dpi=150)
    plt.close(fig)
    print(f"Đã vẽ sach_{ten}.png")


# ------------------------------ NHẬP DỮ LIỆU -------------------------------
def hoi(s, md=None):
    while True:
        v = input(f"  {s}" + (f" [Enter = {md}]" if md is not None else "") + ": ").strip()
        if v or md is not None:
            return v or str(md)


def hoi_dung(s, md, doi):
    while True:
        try:
            v = hoi(s, md)
            return doi(v)
        except Exception as e:
            print(f"   ! Nhập chưa đúng ({e}), nhập lại.")


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass
    if len(sys.argv) > 1:
        if sys.argv[1] not in DE:
            sys.exit("Chọn một trong: " + ", ".join(DE))
        giai(sys.argv[1], DE[sys.argv[1]])
        return

    def kt_ham(s):
        ham(s)(0.5)
        return s

    def so(s):
        return float(eval(s.replace("^", "**"), {"__builtins__": {}}, NS))
    while True:
        c = input("\nGõ a, b, c (Câu 41), cau3, vd6 để giải đề có sẵn, hoặc Enter để NHẬP ĐỀ MỚI: ").strip()
        if c in DE:
            ten, de = c, DE[c]
        else:
            print("\nNHẬP ĐỀ (x^2 là bình phương, nhân phải có dấu *, biến là x)")
            print("  Dạng 1:  [p u']' - q u = λ r u          Dạng 2 (sách):  -[p u']' + q u = λ r u")
            dang = "sach" if hoi("Chọn dạng", 1) == "2" else "de"
            de = dict(dang=dang, p=hoi_dung("p(x)", None, kt_ham), q=hoi_dung("q(x)", 0, kt_ham),
                      r=hoi_dung("r(x)", 1, kt_ham))
            while True:
                de.update(a=hoi_dung("a", 0, so), b=hoi_dung("b", 1, so), h=hoi_dung("h", 0.1, so))
                n = (de["b"] - de["a"]) / de["h"] if de["h"] > 0 else 0
                if n > 2.5 and abs(n - round(n)) < 1e-6:
                    break
                print("   ! Cần a < b, h > 0 và (b - a)/h là số nguyên >= 3.")
            de["k"] = hoi("Hàm riêng cần in (all = tất cả; 3 = ba hàm đầu; 1,m = gần 0 nhất và trội nhất)", "all")
            ten = re.sub(r"[^\w-]", "_", hoi("Tên bài (dùng đặt tên file)", "moi"))
        print()
        try:
            giai(ten, de)
        except ValueError as e:
            print(f"   ! {e}")
        if input("\nGiải bài khác? (y/n) [Enter = n]: ").strip().lower() != "y":
            break


if __name__ == "__main__":
    main()
