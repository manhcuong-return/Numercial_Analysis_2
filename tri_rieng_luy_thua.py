# -*- coding: utf-8 -*-
"""
BÀI TOÁN TRỊ RIÊNG - PHƯƠNG PHÁP SAI PHÂN + PHƯƠNG PHÁP LŨY THỪA

    Dạng sách:  -[p u']' + q u = λ r u      (λ > 0)
    Dạng đề  :   [p u']' - q u = λ r u      (λ < 0, bằng -λ của sách)
    u(a) = u(b) = 0

CÁC BƯỚC
    1. Lập lưới
    2. Lập hệ sai phân, viết thành A y = μ B y  <=>  M y = μ y  với M = B^-1 A
    3. Tìm trị riêng bằng phương pháp lũy thừa
         3A. Lũy thừa với M            -> trị riêng TRỘI NHẤT (|λ| lớn nhất)
         3B. Lũy thừa với G = A^-1 B   -> trị riêng GẦN 0 NHẤT (lũy thừa nghịch đảo)
         3C. Xuống thang               -> các trị riêng tiếp theo
    4. Hàm riêng: chính là véctơ mà dãy lặp hội tụ tới
    5. Kiểm tra (thế lại, trực giao, đối chiếu phương pháp định thức) và sai số

CHẠY
    python tri_rieng_luy_thua.py          -> hỏi từng dữ liệu
    python tri_rieng_luy_thua.py a        -> đề có sẵn: a, b, c (Câu 41), cau3, vd6 (Ví dụ 6)
CHỌN HÀM RIÊNG CẦN IN:  all = tất cả;  3 = ba hàm đầu;  1,m = gần 0 nhất và trội nhất
    (hàm trội nhất luôn được in kèm vì đó là kết quả trực tiếp của phương pháp lũy thừa)
CUỐI CHƯƠNG TRÌNH in "BÀI LÀM ĐỂ CHÉP" (bản gọn để viết vào giấy thi)
KẾT QUẢ LƯU:  bai_lam_lt_<tên>.txt (bản gọn),  luy_thua_<tên>.txt (bản đầy đủ),
              luy_thua_<tên>.csv (các hàm riêng đã tính),  luy_thua_<tên>.png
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
EPS = 1e-11              # dừng lặp khi max|v(s) - v(s-1)| < EPS
LAP_MAX = 200000         # số bước lặp tối đa cho mỗi trị riêng
NS = {k: getattr(np, k) for k in ("exp", "sin", "cos", "tan", "log", "sqrt", "pi", "e", "abs")}
NS["ln"] = np.log


def ham(s):
    ma = compile(s.replace("^", "**"), "<ham>", "eval")
    return lambda x: float(eval(ma, {"__builtins__": {}}, {**NS, "x": x}))


# ------------------------------- TÍNH TOÁN ---------------------------------
def lap_he(p, q, r, a, b, N):
    """Bước 1, 2: lưới x, a_i (i = 1..N), d_i, f_i, g_i = a_i + a_(i+1) + h^2 d_i, h^2 f_i (i = 1..N-1)."""
    h = (b - a) / N
    x = a + h * np.arange(N + 1)
    ai = np.array([p(t - h / 2) for t in x[1:]])
    d = np.array([q(t) for t in x[1:N]])
    f = np.array([r(t) for t in x[1:N]])
    if not (ai.min() > 0 and f.min() > 0):
        raise ValueError("Cần p(x) > 0 và r(x) > 0 trên [a, b].")
    return h, x, ai, d, f, ai[:-1] + ai[1:] + h**2 * d, h**2 * f


def ma_tran_M(ai, g, hf):
    """M = B^-1 A: chia phương trình thứ i cho h^2 f_i."""
    A = np.diag(g) - np.diag(ai[1:-1], 1) - np.diag(ai[1:-1], -1)
    return A / hf[:, None]


def truy_duoi(ai, g, w):
    """Giải A z = w (A ba đường chéo) bằng truy đuổi; w có thể là ma trận nhiều cột."""
    m = len(g)
    P, Q, z = np.zeros(m), np.zeros(np.shape(w)), np.zeros(np.shape(w))
    P[0], Q[0] = ai[1] / g[0], w[0] / g[0]
    for i in range(1, m):
        mau = g[i] - ai[i] * P[i - 1]
        P[i], Q[i] = ai[i + 1] / mau, (w[i] + ai[i] * Q[i - 1]) / mau
    z[m - 1] = Q[m - 1]
    for i in range(m - 2, -1, -1):
        z[i] = P[i] * z[i + 1] + Q[i]
    return z, P, Q


def vi_tri(z):
    """Chỉ số j của phần tử có |z_j| lớn nhất (nếu bằng nhau thì lấy phần tử đầu)."""
    t = np.abs(z)
    return int(np.argmax(t >= t.max() * (1 - 1e-9)))


def luy_thua(C, v0, nhat_ky=None):
    """PHƯƠNG PHÁP LŨY THỪA cho ma trận C.
         z(s) = C v(s-1),   c_s = z(s)_j  (j là vị trí v(s-1)_j = 1),   v(s) = z(s)/(phần tử có |.| lớn nhất)
       Trả về (c, v, số bước lặp, đã hội tụ chưa)."""
    j = vi_tri(v0)
    v = v0 / v0[j]
    for s in range(1, LAP_MAX + 1):
        z = C @ v
        c = z[j]
        j = vi_tri(z)
        moi = z / z[j]
        lech = float(np.max(np.abs(moi - v)))
        if nhat_ky is not None:
            nhat_ky.append((s, c, j, lech, z if s <= 12 or len(z) <= 4 else None, moi if s <= 12 or len(z) <= 4 else None))
        v = moi
        if lech < EPS:
            return c, v, s, True
    return c, v, LAP_MAX, False


def xuong_thang(C, c, y, hf):
    """Bỏ trị riêng c đã tìm được khỏi C:  C' = C - c · y (By)^T / (y^T B y)."""
    By = hf * y
    return C - c * np.outer(y, By) / (y @ By)


def dem_nghiem(mu, g, hf, ai):
    """Số trị riêng nhỏ hơn mu = số tỉ số R_k = Δ_k/Δ_(k-1) âm (CHỈ DÙNG ĐỂ KIỂM TRA)."""
    dem, R = 0, 1.0
    for k in range(len(g)):
        R = g[k] - mu * hf[k] - (ai[k] ** 2 / R if k else 0.0)
        if R == 0:
            R = 1e-300
        dem += R < 0
    return dem


def tri_rieng_dinh_thuc(k, g, hf, ai):
    """Trị riêng thứ k theo phương pháp định thức + chia đôi (CHỈ DÙNG ĐỂ ĐỐI CHIẾU)."""
    ben = np.concatenate(([0], ai[1:-1])) + np.concatenate((ai[1:-1], [0]))
    lo, hi = float(np.min((g - ben) / hf)), float(np.max((g + ben) / hf))
    rong = 1e-6 * max(1.0, hi - lo)
    lo, hi = lo - rong, hi + rong
    while True:
        c = (lo + hi) / 2
        if not lo < c < hi:
            return c
        if dem_nghiem(c, g, hf, ai) >= k:
            hi = c
        else:
            lo = c


def v_dau(m):
    """Các véctơ đầu, thử lần lượt. Véctơ (1,...,1) có thể vuông góc với véctơ riêng cần tìm
    (khi bài toán đối xứng), lúc đó dãy lặp ra nhầm trị riêng khác nên phải đổi véctơ đầu."""
    yield "(1, 1, ..., 1)", np.ones(m)
    yield "(1/m, 2/m, ..., 1)", np.arange(1, m + 1) / m
    for hat in range(1, 6):
        yield f"ngẫu nhiên số {hat}", np.random.default_rng(hat).uniform(-1, 1, m)


def tim_mot_phia(C, cac_k, nghich, ai, g, hf, nhat_ky=None):
    """Lũy thừa + xuống thang: tìm lần lượt các trị riêng có chỉ số trong cac_k.
    nghich = False: C = M, trị riêng của C là μ;   nghich = True: C = G, trị riêng của C là 1/μ."""
    kq = {}
    for k in cac_k:
        for ten_v, v0 in v_dau(len(g)):
            nk = [] if nhat_ky is not None and not kq else None
            c, y, s, ok = luy_thua(C, v0, nk)
            mu = 1 / c if nghich else c
            # đúng trị riêng thứ k <=> có đúng k-1 trị riêng nhỏ hơn nó
            if ok and mu > 0 and dem_nghiem(mu * (1 - 1e-7), g, hf, ai) == k - 1 \
                    and dem_nghiem(mu * (1 + 1e-7), g, hf, ai) == k:
                break
        else:
            raise ValueError(f"Phương pháp lũy thừa không tách được trị riêng thứ {k} "
                             "(hai trị riêng quá gần nhau). Hãy dùng phương pháp định thức cho bài này.")
        if nk is not None:
            nhat_ky.extend(nk)
        kq[k] = dict(mu=mu, c=c, y=y, s=s, v0=ten_v, nghich=nghich)
        C = xuong_thang(C, c, y, hf)
    return kq


def ma_tran_G(ai, g, hf):
    """G = A^-1 B, tính bằng truy đuổi (không cần công thức ma trận nghịch đảo)."""
    return truy_duoi(ai, g, np.diag(hf))[0]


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


# --------------------------- TRÌNH BÀY CÔNG THỨC ---------------------------
def duoi(n):
    """Số viết nhỏ phía dưới: 12 -> ₁₂."""
    return str(n).translate(str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉"))


def tren(n):
    """Chỉ số bước lặp viết phía trên: 3 -> ⁽³⁾."""
    return "⁽" + str(n).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")) + "⁾"


def dep(bt):
    """x^2 -> x², 4*x -> 4x cho giống chữ viết tay."""
    bt = bt.replace("**", "^")
    bt = re.sub(r"\^(\d+)", lambda t: t.group(1).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")), bt)
    bt = re.sub(r"\b(sin|cos|tan)\(x\)([⁰¹²³⁴⁵⁶⁷⁸⁹]+)", r"\1\2x", bt)
    return bt.replace("*", "·").replace("·x", "x").replace("·(", "(")


def so6(t):
    """Số 6 chữ số thập phân; số quá nhỏ hoặc quá lớn thì viết dạng mũ."""
    return f"{t:.6f}" if t == 0 or 1e-3 <= abs(t) < 1e7 else f"{t:.6e}"


def vecto(v, n=4):
    """(v1; v2; v3; ...; vm) rút gọn."""
    s = [f"{t + 0.0:.6f}" for t in v]
    return "(" + "; ".join(s if len(s) <= n + 1 else s[:n - 1] + ["..."] + s[-1:]) + ")"


def day(mau, m):
    """Liệt kê: day('w_{}', 2) -> w_1, w_2;  day('w_{}', 9) -> w_1, ..., w_9."""
    return ", ".join(mau.format(i) for i in ((1, 2)[:m] if m <= 2 else (1, "...", m))).replace(mau.format("..."), "...")


def ten_v0(ten, m):
    """Tên véctơ đầu, viết đủ phần tử khi m nhỏ."""
    if m <= 4 and ten[0] == "(":
        return vecto(dict(v_dau(m))[ten]) if "/m" in ten else "(" + "; ".join(["1"] * m) + ")"
    return ten.replace("/m", f"/{m}")


def bang_lap(nk, nghich, L, k, dau_dong="  ", so_dau=8, ten=None):
    """Bảng các bước lặp: vài dòng đầu và hai dòng cuối."""
    m = len(nk[0][4])
    kem = m <= 4
    ds = [f"{'s':>6} {'c_s':>16}"]
    if nghich:
        ds[0] += f" {(ten or L + duoi(k)) + ' ≈ 1/c_s':>16}"
    ds[0] += f" {'max|v(s)-v(s-1)|':>18}" + ("   v(s)" if kem else f" {'j':>5}")
    ds.append("-" * (len(ds[0]) + (10 * m if kem else 0)))
    for t, (s, c, j, lech, _, v) in enumerate(nk):
        if so_dau <= t < len(nk) - 2:
            if t == so_dau:
                ds.append(f"{'...':>6}")
            continue
        ds.append(f"{s:>6} {so6(c):>16}" + (f" {1 / c:>16.6f}" if nghich else "")
                  + f" {lech:>18.2e}" + ("   " + vecto(v) if kem else f" {j + 1:>5}"))
    return [dau_dong + t for t in ds]


# ------------------------- BÀI LÀM GỌN ĐỂ CHÉP ----------------------------
def bai_lam(de, t):
    """Trả về các dòng của bài làm gọn, số liệu lấy từ kết quả đã tính (t)."""
    N, h, x, ai, d, f, g, hf, dau, kq, cot, gan, troi, M, nkA, nkB, sig, lam = (t[k] for k in (
        "N", "h", "x", "ai", "d", "f", "g", "hf", "dau", "kq", "cot", "gan", "troi", "M", "nkA", "nkB", "sig", "lam"))
    m, D = N - 1, []
    v = D.append
    F = lambda s: f"{s:.6f}"
    a, b, L = de["a"], de["b"], "μ" if dau < 0 else "λ"
    Ls = f"({L} + σ)" if sig else L               # trị riêng của M (đã dời σ nếu q < 0)
    v("Bài làm")
    v("")
    if de.get("mo_dau"):
        v(de["mo_dau"])
    v(f"Xét p(x) = {dep(de['p'])},  q(x) = {dep(de['q'])},  r(x) = {dep(de['r'])}  trên [{a:g}; {b:g}],")
    v(f"với điều kiện biên u({a:g}) = u({b:g}) = 0.")
    v(f"Trên [{a:g}; {b:g}] ta có p > 0, " + ("q ≥ 0, " if d.min() >= 0 else "") + "r > 0.")
    v("Đổi dấu hai vế của phương trình và đặt μ = -λ, ta được:" if dau < 0 else "Phương trình có dạng:")
    v(f"      -[p u']' + q u = {L} r u,     u({a:g}) = u({b:g}) = 0")
    v("")
    v("1. Bài toán sai phân")
    v(f"   Bước lưới h = {h:.6g},  N = ({b:g} - {a:g})/{h:.6g} = {N},  xᵢ = {f'{a:g} + ' if a else ''}{h:.6g}i"
      f"  (i = 0, 1, ..., {N}).")
    v("   Đặt  aᵢ = p(xᵢ - h/2),   dᵢ = q(xᵢ),   fᵢ = r(xᵢ),   gᵢ = aᵢ + aᵢ₊₁ + h²dᵢ.")
    v("   Dùng sai phân trung tâm rồi nhân với h², ta được hệ:")
    v(f"      -aᵢ yᵢ₋₁ + gᵢ yᵢ - aᵢ₊₁ yᵢ₊₁ = {L} h²fᵢ yᵢ,   i = 1{', ...' if m > 2 else ''}, {m};     y₀ = y{duoi(N)} = 0")
    v(f"   Tại i = 1 (x₁ = {x[1]:.6g}):")
    v(f"      a₁ = p({x[1] - h / 2:.6g}) = {F(ai[0])};   a₂ = p({x[1] + h / 2:.6g}) = {F(ai[1])};"
      f"   d₁ = {F(d[0])};   f₁ = {F(f[0])}")
    v(f"      g₁ = {F(ai[0])} + {F(ai[1])} + {h**2:.6g}·{F(d[0])} = {F(t['g0'][0])};   h²f₁ = {F(hf[0])}")
    v("")
    v("2. Đưa về bài toán trị riêng của ma trận")
    v(f"   Hệ trên có dạng  A y = {L} B y,  với A là ma trận ba đường chéo, B = diag({'h²f₁, h²f₂' if m == 2 else 'h²f₁, ..., h²f' + duoi(m)}).")
    if sig:
        v(f"   Vì q(x) < 0 tại một số điểm nên cộng σB vào A với σ = {F(sig)} (thay gᵢ bởi gᵢ + σh²fᵢ);")
        v(f"   khi đó mọi trị riêng tăng thêm σ và đều dương, tìm xong thì trừ lại σ. Véctơ riêng không đổi.")
    v(f"   Chia phương trình thứ i cho h²fᵢ, ta được  M y = {Ls} y,  M = B⁻¹A:")
    if m <= 4:
        for i in range(m):
            v("      " + ("M = [ " if i == 0 else "    [ ") + "  ".join(f"{s + 0.0:>12.6f}" for s in M[i]) + " ]")
    else:
        v("      Mᵢ,ᵢ₋₁ = -aᵢ/(h²fᵢ),    Mᵢ,ᵢ = gᵢ/(h²fᵢ),    Mᵢ,ᵢ₊₁ = -aᵢ₊₁/(h²fᵢ)")
        v(f"      Hàng 1:   M₁₁ = {F(M[0, 0])};   M₁₂ = {F(M[0, 1])}")
        v(f"      Hàng 2:   M₂₁ = {F(M[1, 0])};   M₂₂ = {F(M[1, 1])};   M₂₃ = {F(M[1, 2])}")
        v("      ................................................")
        v(f"      Hàng {m}:  M{duoi(m)},{duoi(m - 1)} = {F(M[-1, -2])};   M{duoi(m)},{duoi(m)} = {F(M[-1, -1])}")
    v("   Vì A đối xứng, xác định dương và B là ma trận chéo dương nên các trị riêng của M đều thực,")
    v("   dương và khác nhau. Do đó áp dụng được phương pháp lũy thừa.")
    v("")
    v(f"3. Tìm trị riêng trội nhất bằng phương pháp lũy thừa")
    v(f"   Chọn v⁽⁰⁾ = {ten_v0(kq[m]['v0'], m)}. Với s = 1, 2, ... tính:")
    v("      z⁽ˢ⁾ = M v⁽ˢ⁻¹⁾,    cₛ = thành phần thứ j của z⁽ˢ⁾ (j là vị trí mà v⁽ˢ⁻¹⁾ bằng 1),")
    v("      v⁽ˢ⁾ = z⁽ˢ⁾ chia cho thành phần có trị tuyệt đối lớn nhất của nó.")
    v(f"   Khi đó cₛ → {L}{duoi(m)}{' + σ' if sig else ''} (trị riêng lớn nhất), v⁽ˢ⁾ → véctơ riêng tương ứng.")
    z1, v1, j1 = nkA[0][4], nkA[0][5], nkA[0][2]
    v(f"   Bước 1:  z⁽¹⁾ = {vecto(z1)}")
    v(f"            chia cho z{duoi(j1 + 1)} = {F(z1[j1])}:  v⁽¹⁾ = {vecto(v1)}")
    v("   Tiếp tục lặp:")
    D.extend(bang_lap(nkA, False, L, m, "   ", 6))
    v(f"   Dừng sau {kq[m]['s']} bước (ε = {EPS:g}):  {L}{duoi(m)} ≈ {F(kq[m]['mu'] - sig)}"
      + (f",  suy ra λ{duoi(m)} = -μ{duoi(m)} ≈ {F(lam[m])}" if dau < 0 else "") + ".")
    v("")
    v("4. Tìm trị riêng gần 0 nhất bằng phương pháp lũy thừa nghịch đảo")
    v(f"   Từ A y = {Ls} B y suy ra  A⁻¹B y = (1/{Ls}) y.  Vậy 1/{f"({L}₁ + σ)" if sig else L + "₁"} là trị riêng trội nhất của G = A⁻¹B.")
    v("   Áp dụng phương pháp lũy thừa cho G. Không cần tính A⁻¹: mỗi bước giải hệ ba đường chéo")
    v("      A z⁽ˢ⁾ = B v⁽ˢ⁻¹⁾   (phương pháp truy đuổi)")
    v(f"   rồi lấy cₛ và v⁽ˢ⁾ như trên. Khi đó 1/cₛ → {L}₁{' + σ' if sig else ''}.")
    z1, v1, j1 = nkB[0][4], nkB[0][5], nkB[0][2]
    v(f"   Với v⁽⁰⁾ = {ten_v0(kq[1]['v0'], m)}:")
    v(f"      z⁽¹⁾ = {vecto(z1)};   chia cho z{duoi(j1 + 1)} = {F(z1[j1])}")
    v(f"      v⁽¹⁾ = {vecto(v1)}")
    D.extend(bang_lap(nkB, True, L, 1, "   ", 6, f"{L}₁+σ" if sig else None))
    v(f"   Dừng sau {kq[1]['s']} bước:  {L}₁ ≈ {F(kq[1]['mu'] - sig)}"
      + (f",  suy ra λ₁ = -μ₁ ≈ {F(lam[1])}" if dau < 0 else "") + ".")
    v("")
    muc = 5
    giua = [k for k in cot if k not in (1, m)]
    if giua:
        v(f"{muc}. Tìm các trị riêng tiếp theo bằng phương pháp xuống thang")
        muc += 1
        v("   Gọi c, y là trị riêng và véctơ riêng vừa tìm được của ma trận C (C = G hoặc C = M). Lập")
        v("      C' = C - c·y(By)ᵀ/(yᵀBy).")
        v("   C' có các trị riêng như C, riêng c được thay bằng 0. Áp dụng phương pháp lũy thừa cho C'")
        v("   được trị riêng tiếp theo.")
        for k in giua:
            u = kq[k]
            v(f"      Lần {'xuống thang thứ ' + str(k - 1 if u['nghich'] else m - k)} của {'G' if u['nghich'] else 'M'}"
              f" ({u['s']} bước lặp):  c = {so6(u['c'])}"
              + (f",  {L}{duoi(k)} = 1/c{' - σ' if sig else ''} = {F(u['mu'] - sig)}" if u["nghich"]
                 else f",  {L}{duoi(k)} = {F(u['mu'] - sig)}")
              + (f",  λ{duoi(k)} = {F(lam[k])}" if dau < 0 else ""))
        v("")
    v(f"{muc}. Hàm riêng")
    v("   Véctơ v⁽ˢ⁾ ở bước lặp cuối cho giá trị gần đúng của hàm riêng tại các nút (max|yᵢ| = 1, y₀ = "
      f"y{duoi(N)} = 0):")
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
        v(f"{i:>7} {x[i]:>8.4g}" + "".join(f"{round(t['Z'][k][i], 6) + 0.0:>18.6f}" for k in cot))
    v("")
    v(f"{muc + 1}. Kết luận")
    for k in cot:
        ghi = [s for s, c in (("gần 0 nhất", k == gan), ("trội nhất", k == troi)) if c]
        v(f"   λ{duoi(k)} ≈ {lam[k]:.4f}" + (f" ({', '.join(ghi)})" if ghi else "")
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
    h, x, ai, d, f, g0, hf = lap_he(p, q, r, a, b, N)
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
    out("  Phương pháp: sai phân + LŨY THỪA")
    out("=" * 78)
    if dau < 0:
        out("Đề có dạng [p u']' - q u = λ r u. Đổi dấu hai vế và đặt μ = -λ, được dạng của sách:")
        out("     -[p u']' + q u = μ r u")
        out("Tìm μ trước, sau đó λ = -μ. Hàm riêng không thay đổi.")

    # ---- Bước 1
    out(f"\nBƯỚC 1. LƯỚI:  N = {N},  x_i = {a:g} + {h:.6g}·i,  y_0 = y_{N} = 0,  còn {m} ẩn {day('y_{}', m)}")
    chu_thich("""
KÍ HIỆU
  h : bước lưới;   N : số khoảng chia;   x_i : nút lưới thứ i
  y_i : giá trị gần đúng của u(x_i)
CÔNG THỨC
  N = (b - a)/h,    x_i = a + i·h  (i = 0..N)""")

    # ---- Bước 2
    out(f"BƯỚC 2. HỆ SAI PHÂN VÀ DẠNG MA TRẬN  M y = {L} y")
    chu_thich(f"""
KÍ HIỆU
  a_i : giá trị p tại điểm giữa x_(i-1) và x_i;    d_i = q(x_i);    f_i = r(x_i)
PHƯƠNG PHÁP: thay đạo hàm bằng sai phân trung tâm bước h/2, áp dụng hai lần
  [p u']'_i ≈ [a_(i+1)(y_(i+1) - y_i) - a_i(y_i - y_(i-1))] / h^2
  Thay vào phương trình tại x_i, nhân h^2 và chuyển phần chứa {L} sang vế phải:
  -a_i y_(i-1) + g_i y_i - a_(i+1) y_(i+1) = {L} h^2 f_i y_i,    i = 1..{m}
CÔNG THỨC
  a_i = p(x_i - h/2),    g_i = a_i + a_(i+1) + h^2 d_i
DẠNG MA TRẬN
  A y = {L} B y,   A : ma trận ba đường chéo (-a_i, g_i, -a_(i+1)),   B = diag(h^2 f_i)
  Chia phương trình thứ i cho h^2 f_i:   M y = {L} y,   M = B^-1 A
  M_(i,i-1) = -a_i/(h^2 f_i),    M_(i,i) = g_i/(h^2 f_i),    M_(i,i+1) = -a_(i+1)/(h^2 f_i)
THAY SỐ MẪU (i = 1, x_1 = {x[1]:.6g})
  a_1 = p({x[1] - h / 2:.6g}) = {fx(ai[0])},    a_2 = p({x[1] + h / 2:.6g}) = {fx(ai[1])}
  d_1 = {fx(d[0])},    f_1 = {fx(f[0])}
  g_1 = {fx(ai[0])} + {fx(ai[1])} + {h**2:.6g}·{fx(d[0])} = {fx(g0[0])}
  M_11 = {fx(g0[0])}/{fx(hf[0])} = {fx(g0[0] / hf[0])},    M_12 = -{fx(ai[1])}/{fx(hf[0])} = {fx(-ai[1] / hf[0])}""")
    hd = f"{'i':>4} {'x_i':>8} {'a_i':>11} {'a_i+1':>11} {'d_i':>11} {'f_i':>10} {'g_i':>11} {'h^2 f_i':>10}"
    out(hd)
    out("-" * len(hd))
    for i in range(m):
        out(f"{i + 1:>4} {x[i + 1]:>8.4f} {fx(ai[i]):>11} {fx(ai[i + 1]):>11} {fx(d[i]):>11}"
            f" {fx(f[i]):>10} {fx(g0[i]):>11} {fx(hf[i]):>10}")

    # q < 0: dời trị riêng để mọi trị riêng dương (σ = 0 khi q >= 0)
    sig = max(0.0, float(np.max(-d / f)))
    g = g0 + sig * hf
    if sig:
        out(f"\n  CHÚ Ý: q(x) < 0 tại một số điểm nên {L} có thể âm. Dời trị riêng: thay g_i bởi g_i + σ h^2 f_i")
        out(f"  với σ = max(-q_i/r_i) = {fx(sig)}. Mọi trị riêng tăng thêm σ (thành dương), hàm riêng không đổi.")
        out(f"  Từ đây M và G lập từ g_i mới; cuối cùng trừ lại σ.")
    M = ma_tran_M(ai, g, hf)
    out("\n  Ma trận M:")
    if m <= 6:
        for hang in M:
            out("     [" + " ".join(f"{t + 0.0:>13.6f}" for t in hang) + " ]")
    else:
        out(f"     {'i':>4} {'M_(i,i-1)':>15} {'M_(i,i)':>15} {'M_(i,i+1)':>15}      (các phần tử khác bằng 0)")
        for i in range(m):
            out(f"     {i + 1:>4} " + (f"{M[i, i - 1]:>15.6f}" if i else f"{'-':>15}")
                + f" {M[i, i]:>15.6f} " + (f"{M[i, i + 1]:>15.6f}" if i < m - 1 else f"{'-':>15}"))

    # ---- Bước 3: tính
    can = set(CS) | {1, m}
    if sig:                                       # có thể có μ < 0: trị riêng gần 0 nhất nằm giữa dãy
        n0 = dem_nghiem(0.0, g0, hf, ai)
        can |= {k for k in (n0, n0 + 1) if 1 <= k <= m}
    giua = (m + 1) // 2                           # nửa nhỏ tìm từ G, nửa lớn tìm từ M
    k_nho = max(k for k in can if k <= giua)
    k_lon = min(k for k in can if k > giua)
    G = ma_tran_G(ai, g, hf)
    nkA, nkB = [], []
    kq = tim_mot_phia(M, range(m, k_lon - 1, -1), False, ai, g, hf, nkA)
    kq.update(tim_mot_phia(G, range(1, k_nho + 1), True, ai, g, hf, nkB))
    KS = sorted(kq)
    mu = {k: kq[k]["mu"] - sig for k in KS}
    lam = {k: dau * mu[k] for k in KS}
    Z = {k: np.concatenate(([0.0], kq[k]["y"], [0.0])) for k in KS}
    gan, troi = min(KS, key=lambda k: abs(mu[k])), max(KS, key=lambda k: abs(mu[k]))
    cs = " + σ" if sig else ""
    Ls = f"({L} + σ)" if sig else L               # trị riêng của M (đã dời σ nếu q < 0)

    # ---- 3A
    out(f"\nBƯỚC 3. TÌM TRỊ RIÊNG BẰNG PHƯƠNG PHÁP LŨY THỪA")
    chu_thich(f"""
VÌ SAO DÙNG ĐƯỢC
  A đối xứng xác định dương, B chéo dương nên M có {m} trị riêng thực, dương, khác nhau:
     0 < {L}_1 < {f"{L}_2 < ... < " if m > 3 else f"{L}_2 < " if m == 3 else ""}{L}_{m}      (đánh số từ nhỏ đến lớn{", tính cả phần dời σ" if sig else ""})
  và có đủ {m} véctơ riêng {day('w_{}', m)} độc lập tuyến tính.
Ý TƯỞNG
  Viết v(0) = α_1 w_1 + ... + α_{m} w_{m}. Nhân M liên tiếp s lần:
     M^s v(0) = {L}_{m}^s [ α_{m} w_{m} + Σ α_k ({L}_k/{L}_{m})^s w_k ]   ->  hướng của w_{m}
  vì |{L}_k/{L}_{m}| < 1. Tỉ số {L}_{m - 1}/{L}_{m} càng gần 1 thì hội tụ càng chậm.
THUẬT TOÁN (cho ma trận C bất kì; ở đây C = M, rồi C = G)
  Chọn v(0) khác 0. Với s = 1, 2, 3, ...
     z(s) = C v(s-1)
     c_s  = z(s)_j            j : vị trí mà v(s-1)_j = 1
     v(s) = z(s) / (phần tử có trị tuyệt đối lớn nhất của z(s))
  Dừng khi max|v(s) - v(s-1)| < ε = {EPS:g}.   c_s -> trị riêng trội nhất,  v(s) -> véctơ riêng""")
    out(f"3A. TRỊ RIÊNG TRỘI NHẤT {L}_{m}: lũy thừa với C = M,  v(0) = {ten_v0(kq[m]['v0'], m)}")
    _, _, j1, _, z1, v1 = nkA[0]
    buoc2 = ""
    if len(nkA) > 1:
        _, c2, j2, _, z2, v2 = nkA[1]
        buoc2 = f"""
  s = 2:  z(2) = M v(1) = {vecto(z2)}
          c_2 = z(2)_{j1 + 1} = {fx(c2)}      (vì v(1)_{j1 + 1} = 1)
          v(2) = z(2)/({fx(z2[j2])}) = {vecto(v2)}"""
    chu_thich(f"""
THAY SỐ MẪU
  s = 1:  z(1) = M v(0) = {vecto(z1)}
          phần tử lớn nhất về trị tuyệt đối: z_{j1 + 1} = {fx(z1[j1])}
          v(1) = z(1)/({fx(z1[j1])}) = {vecto(v1)}{buoc2}""")
    for s in bang_lap(nkA, False, L, m):
        out(s)
    out(f"  Hội tụ sau {kq[m]['s']} bước:  {L}_{m}{cs} = {fx(kq[m]['c'])}"
        + (f"  =>  {L}_{m} = {fx(mu[m])}" if sig else "") + (f"  =>  λ{m} = -μ_{m} = {fx(lam[m])}" if dau < 0 else ""))

    # ---- 3B
    out(f"\n3B. TRỊ RIÊNG GẦN 0 NHẤT {L}_1: lũy thừa với C = G = A^-1 B,  v(0) = {ten_v0(kq[1]['v0'], m)}")
    ten_v, v0 = next((n, v) for n, v in v_dau(m) if n == kq[1]["v0"])
    v0 = v0 / v0[vi_tri(v0)]
    w = hf * v0
    zt, P, Q = truy_duoi(ai, g, w)
    _, _, j1, _, z1, v1 = nkB[0]
    buoc2 = ""
    if len(nkB) > 1:
        _, c2, _, _, z2, _ = nkB[1]
        buoc2 = f"\n  s = 2:  z(2) = {vecto(z2)},   c_2 = z(2)_{j1 + 1} = {fx(c2)},   1/c_2 = {fx(1 / c2)}"
    chu_thich(f"""
PHƯƠNG PHÁP (lũy thừa nghịch đảo)
  A y = {Ls} B y   <=>   A^-1 B y = (1/{Ls}) y
  Trị riêng của G = A^-1 B là 1/{Ls.replace(L, L + "_k")}, lớn nhất là 1/{Ls.replace(L, L + "_1")}.
  Lũy thừa với G cho c_s -> 1/{Ls.replace(L, L + "_1")}.
  Không cần tính A^-1: z(s) = G v(s-1) chính là nghiệm hệ ba đường chéo  A z(s) = B v(s-1).
GIẢI  A z = w  (w = B v) BẰNG TRUY ĐUỔI
  P_1 = a_2/g_1,                          Q_1 = w_1/g_1
  P_i = a_(i+1)/(g_i - a_i P_(i-1)),      Q_i = (w_i + a_i Q_(i-1))/(g_i - a_i P_(i-1)),   i = 2..{m}
  z_{m} = Q_{m},    z_i = P_i z_(i+1) + Q_i,    i = {m - 1}..1
THAY SỐ MẪU (s = 1)
  w_1 = h^2 f_1·v(0)_1 = {fx(hf[0])}·{fx(v0[0])} = {fx(w[0])}
  P_1 = {fx(ai[1])}/{fx(g[0])} = {fx(P[0])},    Q_1 = {fx(w[0])}/{fx(g[0])} = {fx(Q[0])}
  ...
  z_{m} = Q_{m} = {fx(zt[-1])},    ...,    z_1 = P_1 z_2 + Q_1 = {fx(P[0])}·{fx(zt[1])} + {fx(Q[0])} = {fx(zt[0])}
  z(1) = {vecto(z1)};   phần tử lớn nhất z_{j1 + 1} = {fx(z1[j1])}
  v(1) = {vecto(v1)}{buoc2}""")
    for s in bang_lap(nkB, True, L, 1, ten=f"{L}₁+σ" if sig else None):
        out(s)
    out(f"  Hội tụ sau {kq[1]['s']} bước:  c = {kq[1]['c']:.9f},  {L}_1{cs} = 1/c = {fx(kq[1]['mu'])}"
        + (f"  =>  {L}_1 = {fx(mu[1])}" if sig else "") + (f"  =>  λ1 = -μ_1 = {fx(lam[1])}" if dau < 0 else ""))

    # ---- 3C
    if len(KS) > 2:
        out("\n3C. CÁC TRỊ RIÊNG TIẾP THEO: phương pháp xuống thang")
        C, ky, k1, k2 = (G, "G", 1, 2) if k_nho > 1 else (M, "M", m, m - 1)
        c1, y1 = kq[k1]["c"], kq[k1]["y"]
        yBy = float(y1 @ (hf * y1))
        C1 = xuong_thang(C, c1, y1, hf)
        chu_thich(f"""
PHƯƠNG PHÁP
  Đã có trị riêng c và véctơ riêng y của C (C = G hoặc C = M). Lập ma trận
     C' = C - c · y (By)^T / (y^T B y)        tức là  C'_(ij) = C_(ij) - c·y_i·(h^2 f_j y_j)/S
     S = y^T B y = Σ h^2 f_i y_i^2
  Vì các véctơ riêng trực giao theo B (w_k^T B w_l = 0 khi k ≠ l) nên:
     C' y = c y - c y = 0      và      C' w_k = c_k w_k  với các véctơ riêng còn lại
  => c bị thay bằng 0, các trị riêng khác giữ nguyên. Lũy thừa với C' cho trị riêng tiếp theo.
  Lặp lại:  từ G được {L}_2, {L}_3, ... (tăng dần);   từ M được {L}_{m - 1}, {L}_{m - 2}, ... (giảm dần)
THAY SỐ MẪU (từ {ky}, bỏ {L}_{k1} để tìm {L}_{k2})
  S = {so6(yBy)},    c = {so6(c1)},    y_1 = {so6(y1[0])}
  {ky}_(11) = {so6(C[0, 0])}
  {ky}'_(11) = {so6(C[0, 0])} - {so6(c1)}·{so6(y1[0])}·({so6(hf[0])}·{so6(y1[0])})/{so6(yBy)} = {so6(C1[0, 0])}""")
    out(f"\n  Các trị riêng đã tìm" + (" (λ = -μ)" if dau < 0 else "") + ":")
    hd = f"{'k':>5} {'ma trận':>18} {'số bước lặp':>12} {'c':>16} {L:>15}" + (f" {'λ':>15}" if dau < 0 else "")
    out(hd)
    out("-" * len(hd))
    truoc = 0
    for k in KS:
        if k - truoc > 1:
            out(f"{'...':>5}")
        truoc = k
        u = kq[k]
        lan = k - 1 if u["nghich"] else m - k
        ma = ("G" if u["nghich"] else "M") + (f", xuống thang {lan}" if lan else "")
        out(f"{k:>5} {ma:>18} {u['s']:>12} {so6(u['c']):>16} {mu[k]:>15.6f}" + (f" {lam[k]:>15.6f}" if dau < 0 else ""))
    out(f"  Quan hệ:  từ G: {L} = 1/c{' - σ' if sig else ''};   từ M: {L} = c{' - σ' if sig else ''}")
    khac = [k for k in KS if kq[k]["v0"] != "(1, 1, ..., 1)"]
    if khac:
        out(f"  Với k = {', '.join(map(str, khac))}: v(0) = (1, ..., 1) (gần như) không có thành phần theo véctơ riêng cần tìm")
        out("  nên chương trình đã đổi sang v(0) khác: " + "; ".join(sorted({kq[k]["v0"] for k in khac})))
    out(f"  Gần 0 nhất (|λ| nhỏ nhất): λ{gan};     trội nhất (|λ| lớn nhất): λ{troi}")

    # ---- Bước 4
    out("\nBƯỚC 4. HÀM RIÊNG")
    chu_thich(f"""
PHƯƠNG PHÁP
  Véctơ v(s) ở bước lặp cuối chính là véctơ riêng: y_i = v(s)_i, i = 1..{m}. Thêm y_0 = y_{N} = 0.
  Do cách chia ở mỗi bước lặp nên max|y_i| = 1. Nhân cả cột với một số khác 0 vẫn là hàm riêng đó.
KÍ HIỆU:  mỗi cột y_i dưới đây là giá trị tại x_i của hàm riêng ứng với λ ghi trên đầu cột""")

    def bang(cot, W):
        out(" " * 13 + "".join(f"{f'λ{k}={lam[k]:.4f}':>16}" for k in cot))
        hd = f"{'i':>4} {'x_i':>8}" + "".join(f"{'y_i':>16}" for _ in cot)
        out(hd)
        out("-" * len(hd))
        for i in range(N + 1):
            out(f"{i:>4} {x[i]:>8.4f}" + "".join(f"{round(W[k][i], 6) + 0.0:>16.6f}" for k in cot))

    chinh = list(dict.fromkeys([gan, troi] if tat_ca else CS + [m]))
    for j in range(0, len(chinh), SO_COT):
        out("  Bảng 4a. Kết quả của phương pháp lũy thừa (max|y| = 1):")
        bang(chinh[j:j + SO_COT], Z)
        out()
    so_sanh = [k for k in chinh if abs(Z[k][1]) > 1e-3]      # y_1 quá nhỏ thì chia cho nó mất chính xác
    for j in range(0, len(so_sanh), SO_COT):
        out("  Bảng 4b. Chia cho y_1 (để so với cách định thức, chọn y_1 = 1):")
        bang(so_sanh[j:j + SO_COT], {k: Z[k] / Z[k][1] for k in so_sanh})
        out()
    if tat_ca:
        out(f"  Bảng 4c. Toàn bộ {m} hàm riêng (max|y| = 1):")
        for j in range(0, m, SO_COT):
            bang(CS[j:j + SO_COT], Z)
            out()

    # ---- Bước 5
    out("BƯỚC 5. KIỂM TRA VÀ SAI SỐ")
    chu_thich(f"""
KÍ HIỆU
  thế lại : max|M y - {L} y|/{L}, phải gần 0 (đúng là trị riêng và véctơ riêng)
  định thức : trị riêng tính độc lập từ Δ_{m} = 0 (chia đôi), dùng để đối chiếu
  đổi dấu : số lần hàm riêng đổi dấu trong (a, b); lý thuyết: hàm thứ k đổi dấu k - 1 lần""")
    tot = max(1, m // 3)
    hd = f"{'k':>4} {'λ lũy thừa':>16} {'λ định thức':>16} {'chênh lệch':>11} {'thế lại':>9} {'đổi dấu':>8}"
    out(hd)
    out("-" * len(hd))
    for k in KS:
        dt = dau * tri_rieng_dinh_thuc(k, g0, hf, ai)
        y = kq[k]["y"]
        du = np.max(np.abs(M @ y - kq[k]["mu"] * y)) / kq[k]["mu"]
        w = y[np.abs(y) > 1e-7]
        dd = f"{int(np.sum(w[:-1] * w[1:] < 0))}" if k <= tot else "-"
        out(f"{k:>4} {lam[k]:>16.6f} {dt:>16.6f} {abs(lam[k] - dt):>11.1e} {du:>9.1e} {dd:>8}")
    Yc = np.column_stack([kq[k]["y"] / np.sqrt(kq[k]["y"] @ (hf * kq[k]["y"])) for k in KS])
    tg = np.abs(Yc.T @ (hf[:, None] * Yc) - np.eye(len(KS))).max()
    out(f"  Trực giao: max|y_k^T B y_l| (k ≠ l, đã chuẩn hóa y^T B y = 1) = {tg:.1e}   (lý thuyết: 0)")
    ks = [k for k in CS if k <= tot]
    if ks:
        def luoi_min(n):
            _, _, a2, d2, f2, g2, hf2 = lap_he(p, q, r, a, b, N * n)
            s2 = max(0.0, float(np.max(-d2 / f2)))
            g2 = g2 + s2 * hf2
            u = tim_mot_phia(ma_tran_G(a2, g2, hf2), range(1, max(ks) + 1), True, a2, g2, hf2)
            return [dau * (u[k]["mu"] - s2) for k in ks]
        l2, l4 = luoi_min(2), luoi_min(4)
        out("\n  Sai số do lưới (chạy lại phương pháp lũy thừa với h/2 và h/4):")
        e1, e2 = lam[ks[0]] - l2[0], l2[0] - l4[0]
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
            out(f"{k:>4} {lam[k]:>13.6f} {l2[j]:>13.6f} {l4[j]:>13.6f}"
                f" {np.log2(abs((lam[k] - l2[j]) / (l2[j] - l4[j]))):>6.2f} {ns:>12.4f}"
                f" {abs((lam[k] - ns) / ns) * 100:>8.2f}%")
    if m > 6:
        out(f"  Chú ý: các λ bậc cao (nhất là λ{m}) chỉ là trị riêng của hệ sai phân với h này;"
            " chia nhỏ h thì chúng thay đổi nhiều.")

    out("\nKẾT LUẬN:  " + ";  ".join(f"λ{k} ≈ {lam[k]:.4f}" for k in chinh[:6]))
    out(f"  Gần 0 nhất: λ{gan} = {fx(lam[gan])};    trội nhất: λ{troi} = {fx(lam[troi])}")
    out("  Hàm riêng tương ứng: các cột ở Bước 4.")

    with open(f"luy_thua_{ten}.txt", "w", encoding="utf-8") as tep:
        tep.write("\n".join(dong) + "\n")
    np.savetxt(f"luy_thua_{ten}.csv", np.column_stack([x] + [Z[k] for k in KS]), delimiter=",", fmt="%.10g",
               comments="", header="x," + ",".join(f"y{k}" for k in KS))
    print(f"\nĐã lưu luy_thua_{ten}.txt và luy_thua_{ten}.csv")
    cot = chinh if len(chinh) <= 4 else chinh[:3] + [chinh[-1]]
    BL = bai_lam(de, dict(N=N, h=h, x=x, ai=ai, d=d, f=f, g=g, g0=g0, hf=hf, dau=dau, kq=kq, cot=cot, gan=gan,
                          troi=troi, M=M, nkA=nkA, nkB=nkB, sig=sig, lam=lam, Z=Z))
    print("\n" + "#" * 78)
    print("#  BÀI LÀM ĐỂ CHÉP  (bản gọn, số liệu lấy từ kết quả ở trên)")
    print("#" * 78 + "\n")
    print("\n".join(BL))
    print("\n" + "-" * 78)
    print("SOÁT LẠI TRƯỚC KHI NỘP (không chép phần này)")
    if dau < 0:
        print(f"  [ ] Đã đổi từ μ về λ = -μ:  λ1 = {fx(lam[1])}, không phải {fx(mu[1])}")
    print("  [ ] p, q, r, a, b, h và điều kiện biên đúng với đề")
    print("  [ ] Tự giải thích được vì sao p > 0, q >= 0, r > 0 trên cả đoạn (code chỉ thử tại các nút)")
    print("  [ ] Có ghi véctơ đầu v(0), công thức lặp và điều kiện dừng")
    print("  [ ] Lũy thừa với M ra trị riêng LỚN nhất; với G = A^-1 B ra 1/(trị riêng NHỎ nhất), nhớ nghịch đảo")
    print("  [ ] Kết luận ghi rõ λ nào đi với hàm riêng nào")
    print("-" * 78)
    with open(f"bai_lam_lt_{ten}.txt", "w", encoding="utf-8") as tep:
        tep.write("\n".join(BL) + "\n")
    print(f"Đã lưu bai_lam_lt_{ten}.txt")
    ve_do_thi(ten, x, Z, lam, chinh if len(chinh) <= 4 else [k for k in (1, 2, 3, m) if k in Z], h)
    return lam, Z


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
        ax.plot(x, Z[k], color="#2a78d6", marker="o", ms=3, lw=1.6)
        ax.axhline(0, color="gray", lw=0.8)
        ax.set_title(f"$\\lambda_{{{k}}}$ = {lam[k]:.4f}", loc="right", fontsize=11)
        ax.set_ylabel("y")
        ax.grid(alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0, 0].set_title(f"Hàm riêng, bài {ten} (h = {h:.4g})", loc="left", fontsize=11)
    axs[-1, 0].set_xlabel("x")
    fig.tight_layout()
    fig.savefig(f"luy_thua_{ten}.png", dpi=150)
    plt.close(fig)
    print(f"Đã vẽ luy_thua_{ten}.png")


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
