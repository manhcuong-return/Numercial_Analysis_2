# -*- coding: utf-8 -*-
"""
GIẢI BÀI TOÁN BIÊN BẰNG PHƯƠNG PHÁP SAI PHÂN
    [p(x) u'(x)]' - q(x) u(x) = -f(x),   a <= x <= b
In lời giải theo từng bước như trình bày bài thi + bảng số liệu.

CÁCH DÙNG:
  Chạy:  python giai_bai_toan_bien.py
  Chương trình sẽ HỎI từng dữ liệu trên terminal (p, q, f, a, b, h, điều kiện biên),
  hoặc cho chọn đề có sẵn a/b/c/d.
  Có thể giải thẳng đề có sẵn:  python giai_bai_toan_bien.py c
  Kết quả in ra màn hình và lưu vào file  ket_qua_cau_<tên>.txt
"""
import sys
import numpy as np

# =====================================================================
#                          NHẬP DỮ LIỆU
# ---------------------------------------------------------------------
# Hàm viết dạng chuỗi, được dùng: exp, sin, cos, tan, log, sqrt, pi, abs
#
# Điều kiện biên nhập đúng như đề, theo dạng:   k1*u'(x) + k0*u(x) = g
#   u(0) = 2            ->  (0, 1, 2)        (loại 1)
#   u'(0) = 1.5         ->  (1, 0, 1.5)      (loại 2)
#   u'(0) - 2u(0) = -1  ->  (1, -2, -1)      (loại 3)
# Chương trình tự nhân với p(a), p(b) để đưa về dạng chuẩn của slide.
# =====================================================================
DU_LIEU = {
    "a": dict(p="x**2 + 1", q="4*x**4 - 4*x**2 + 5", f="1.25*x*exp(-x**2)",
              a=0, b=3, h=0.1, bc_trai=(1, 0, 1.5), bc_phai=(1, 0, 2)),
    "b": dict(p="x**2 + 1", q="4*x**4 - 4*x**2 + 5", f="1.25*x*exp(-x**2)",
              a=0, b=3, h=0.1, bc_trai=(0, 1, 2), bc_phai=(0, 1, 5)),
    "c": dict(p="x**2 + 1", q="4*x**4 - 4*x**2 + 5", f="1.25*x*exp(-x**2)",
              a=0, b=3, h=0.1, bc_trai=(1, -2, -1), bc_phai=(1, -1, -2.5)),
    "d": dict(p="(x + 1)**2", q="x**4 + 1", f="1.25*x**2*cos(x)",
              a=1, b=3, h=0.1, bc_trai=(1, 0, 1.2), bc_phai=(1, 0, -1.15)),
    # Bài mới: thêm một dòng như trên, ví dụ
    # "e": dict(p="...", q="...", f="...", a=0, b=1, h=0.1,
    #           bc_trai=(...), bc_phai=(...)),
}

SO_LE = 6          # số chữ số thập phân khi in
# =====================================================================


_NS = {"exp": np.exp, "sin": np.sin, "cos": np.cos, "tan": np.tan,
       "log": np.log, "sqrt": np.sqrt, "pi": np.pi, "abs": np.abs}


def tao_ham(bieu_thuc):
    bieu_thuc = bieu_thuc.replace("^", "**")          # cho phép gõ x^2
    return lambda x: eval(bieu_thuc, {"__builtins__": {}}, {**_NS, "x": x})


class Ghi:
    """In ra màn hình đồng thời ghi vào file."""
    def __init__(self, ten_file):
        self.f = open(ten_file, "w", encoding="utf-8")

    def __call__(self, s=""):
        print(s)
        self.f.write(s + "\n")

    def dong(self):
        self.f.close()


def mo_ta_bc(bc, diem):
    k1, k0, g = bc
    ve = []
    if k1 != 0:
        ve.append(("" if k1 == 1 else f"{k1:g}*") + f"u'({diem:g})")
    if k0 != 0:
        dau = " + " if (k0 > 0 and ve) else (" - " if k0 < 0 and ve else ("-" if k0 < 0 else ""))
        hs = abs(k0) if ve else abs(k0)
        ve.append(dau + ("" if hs == 1 else f"{hs:g}*") + f"u({diem:g})")
    return "".join(ve) + f" = {g:g}"


def giai(cau, d):
    w = SO_LE
    P, Q, F = tao_ham(d["p"]), tao_ham(d["q"]), tao_ham(d["f"])
    a, b, h = d["a"], d["b"], d["h"]
    N = int(round((b - a) / h))
    x = a + h * np.arange(N + 1)
    out = Ghi(f"ket_qua_cau_{cau}.txt")
    fm = lambda v: f"{v:.{w}f}"

    # ------------------------------------------------------------------
    out("=" * 78)
    out(f"  CÂU {cau})   Giải bài toán biên  [p(x)u'(x)]' - q(x)u(x) = -f(x)")
    out("=" * 78)
    out(f"  p(x) = {d['p']}")
    out(f"  q(x) = {d['q']}")
    out(f"  f(x) = {d['f']}")
    out(f"  Đoạn [{a:g}, {b:g}],  bước lưới h = {h:g}")
    out(f"  Điều kiện biên:  {mo_ta_bc(d['bc_trai'], a)} ;   {mo_ta_bc(d['bc_phai'], b)}")

    # ------------------------------------------------------------------
    out("\nBƯỚC 1. LƯỚI SAI PHÂN")
    out(f"  N = (b - a)/h = ({b:g} - {a:g})/{h:g} = {N}")
    out(f"  x_i = {a:g} + i*h ,  i = 0, 1, ..., {N}")
    out("  Ký hiệu: u_i ≈ u(x_i),  p_(i±1/2) = p(x_i ± h/2),  q_i = q(x_i),  f_i = f(x_i)")

    # ------------------------------------------------------------------
    out("\nBƯỚC 2. SAI PHÂN HÓA PHƯƠNG TRÌNH TẠI CÁC ĐIỂM TRONG (i = 1..N-1)")
    out("  Xấp xỉ đạo hàm bằng sai phân trung tâm với bước h/2:")
    out("     [p u']'_i ≈ [ p_(i+1/2)(u_(i+1) - u_i) - p_(i-1/2)(u_i - u_(i-1)) ] / h^2")
    out("  Thay vào phương trình, nhân với h^2:")
    out("     A_i u_(i-1) - B_i u_i + C_i u_(i+1) = -F_i                          (1)")
    out("  với A_i = p_(i-1/2),  C_i = p_(i+1/2),  B_i = A_i + C_i + h^2 q_i,  F_i = h^2 f_i")

    # hệ số tổng quát cho mọi hàng: A_i u_(i-1) - B_i u_i + C_i u_(i+1) = -F_i
    A = np.zeros(N + 1); B = np.zeros(N + 1); C = np.zeros(N + 1); Fv = np.zeros(N + 1)
    pm = np.array([P(xi - h / 2) for xi in x])
    pp = np.array([P(xi + h / 2) for xi in x])
    qv = np.array([Q(xi) for xi in x])
    fv = np.array([F(xi) for xi in x])
    for i in range(1, N):
        A[i], C[i] = pm[i], pp[i]
        B[i] = A[i] + C[i] + h**2 * qv[i]
        Fv[i] = h**2 * fv[i]

    out("\n  Bảng hệ số tại các điểm trong:")
    hd = f"  {'i':>3} {'x_i':>6} {'p_(i-1/2)':>12} {'p_(i+1/2)':>12} {'q_i':>12} {'f_i':>12}" \
         f" {'A_i':>12} {'B_i':>12} {'C_i':>12} {'F_i':>12}"
    out(hd); out("  " + "-" * (len(hd) - 2))
    for i in range(1, N):
        out(f"  {i:>3} {x[i]:>6.2f} {fm(pm[i]):>12} {fm(pp[i]):>12} {fm(qv[i]):>12} {fm(fv[i]):>12}"
            f" {fm(A[i]):>12} {fm(B[i]):>12} {fm(C[i]):>12} {Fv[i]:>12.4e}")

    # ------------------------------------------------------------------
    out("\nBƯỚC 3. ĐƯA ĐIỀU KIỆN BIÊN VỀ DẠNG CHUẨN")
    out("  Dạng chuẩn:  p(a)u'(a) - σ1 u(a) = -μ1 ;   p(b)u'(b) - σ2 u(b) = -μ2")
    loai = {}
    tham_so = {}
    for ten, bc, xb, sig, mu in (("trái", d["bc_trai"], a, "σ1", "μ1"),
                                 ("phải", d["bc_phai"], b, "σ2", "μ2")):
        k1, k0, g = bc
        if k1 == 0:
            loai[ten] = 1
            gt = g / k0
            tham_so[ten] = gt
            out(f"  Biên {ten}: {mo_ta_bc(bc, xb)}  =>  loại 1:  u({xb:g}) = {gt:g}")
        else:
            pb = P(xb)
            s = -(k0 / k1) * pb + 0.0
            m = -(g / k1) * pb + 0.0
            loai[ten] = 3 if s != 0 else 2
            tham_so[ten] = (s, m)
            out(f"  Biên {ten}: {mo_ta_bc(bc, xb)}.  Nhân hai vế với p({xb:g}) = {pb:g}"
                + (f" (sau khi chia cho {k1:g})" if k1 != 1 else "") + ":")
            if s == 0:
                vt = f"p({xb:g})u'({xb:g})"
            else:
                vt = f"p({xb:g})u'({xb:g}) {'-' if s > 0 else '+'} {abs(s):g}*u({xb:g})"
            out(f"      {vt} = {-m + 0.0:g}   =>  {sig} = {s:g},  {mu} = {m:g}"
                f"   (biên loại {loai[ten]})")

    # ------------------------------------------------------------------
    out("\nBƯỚC 4. XẤP XỈ ĐIỀU KIỆN BIÊN (độ chính xác O(h^2))")
    # biên trái
    if loai["trái"] == 1:
        g = tham_so["trái"]
        A[0], B[0], C[0], Fv[0] = 0.0, 1.0, 0.0, g
        out(f"  Biên trái (loại 1):  u_0 = {g:g}")
    else:
        s1, m1 = tham_so["trái"]
        p12 = P(a + h / 2)
        A[0], C[0] = 0.0, p12
        B[0] = p12 + h**2 * qv[0] / 2 + s1 * h
        Fv[0] = h**2 * fv[0] / 2 + m1 * h
        out("  Biên trái: khai triển Taylor, dùng (p u')' = q u - f:")
        out("     p_0 u'_0 ≈ p_(1/2)(u_1 - u_0)/h - (h/2)(q_0 u_0 - f_0)")
        out("  Thay vào điều kiện biên, nhân với h:")
        out("     p_(1/2) u_1 - [p_(1/2) + h^2 q_0/2 + σ1 h] u_0 = -h^2 f_0/2 - μ1 h")
        out(f"  Với p_(1/2) = {fm(p12)}, q_0 = {fm(qv[0])}, f_0 = {fm(fv[0])}:")
        out(f"     {fm(C[0])} u_1 - {fm(B[0])} u_0 = {fm(-Fv[0])}")
    # biên phải
    if loai["phải"] == 1:
        g = tham_so["phải"]
        A[N], B[N], C[N], Fv[N] = 0.0, 1.0, 0.0, g
        out(f"  Biên phải (loại 1):  u_N = u_{N} = {g:g}")
    else:
        s2, m2 = tham_so["phải"]
        pN = P(b - h / 2)
        A[N], C[N] = pN, 0.0
        B[N] = pN + h**2 * qv[N] / 2 - s2 * h
        Fv[N] = h**2 * fv[N] / 2 - m2 * h
        out("  Biên phải: tương tự,")
        out("     p_N u'_N ≈ p_(N-1/2)(u_N - u_(N-1))/h + (h/2)(q_N u_N - f_N)")
        out("     [p_(N-1/2) + h^2 q_N/2 - σ2 h] u_N - p_(N-1/2) u_(N-1) = h^2 f_N/2 - μ2 h")
        out(f"  Với p_(N-1/2) = {fm(pN)}, q_N = {fm(qv[N])}, f_N = {fm(fv[N])}:")
        out(f"     {fm(B[N])} u_{N} - {fm(A[N])} u_{N-1} = {fm(Fv[N])}")

    # ------------------------------------------------------------------
    out(f"\nBƯỚC 5. HỆ PHƯƠNG TRÌNH ĐẠI SỐ ({N + 1} ẩn u_0 ... u_{N}), ma trận 3 đường chéo")
    out("  Viết thống nhất mọi hàng dạng:  A_i u_(i-1) - B_i u_i + C_i u_(i+1) = -F_i")
    for i in range(N + 1):
        if A[i] == 0 and C[i] == 0:          # hàng biên loại 1
            out(f"  ({i:>2})  u_{i} = {Fv[i]:g}")
            continue
        ve = []
        if A[i] != 0: ve.append(f"{fm(A[i])} u_{i-1}")
        ve.append(f"- {fm(B[i])} u_{i}" if ve else f"-{fm(B[i])} u_{i}")
        if C[i] != 0: ve.append(f"+ {fm(C[i])} u_{i+1}")
        out(f"  ({i:>2})  " + " ".join(ve) + f" = {-Fv[i]:.{w+2}f}")
    cheo_troi = all(abs(B[i]) >= abs(A[i]) + abs(C[i]) for i in range(N + 1))
    out("\n  Kiểm tra điều kiện ổn định |B_i| >= |A_i| + |C_i| với mọi i: "
        + ("THỎA MÃN  => ma trận chéo trội, thuật toán truy đuổi ổn định."
           if cheo_troi else "KHÔNG thỏa mãn tại mọi i (cần chú ý tính ổn định)."))

    # ------------------------------------------------------------------
    out("\nBƯỚC 6. GIẢI HỆ BẰNG THUẬT TOÁN TRUY ĐUỔI")
    out("  Đặt  u_i = α_(i+1) u_(i+1) + β_(i+1).  Thay u_(i-1) = α_i u_i + β_i vào hàng i:")
    out("     α_(i+1) = C_i / (B_i - A_i α_i) ,   β_(i+1) = (A_i β_i + F_i) / (B_i - A_i α_i)")
    out("  Hàng 0 có A_0 = 0 nên  α_1 = C_0/B_0 ,  β_1 = F_0/B_0")
    out("  Hàng N cho:  u_N = (A_N β_N + F_N) / (B_N - A_N α_N)")
    out("  Truy đuổi ngược:  u_i = α_(i+1) u_(i+1) + β_(i+1),  i = N-1, ..., 0")

    al = np.zeros(N + 2); be = np.zeros(N + 2)
    for i in range(0, N):
        mau = B[i] - A[i] * al[i]
        al[i + 1] = C[i] / mau
        be[i + 1] = (A[i] * be[i] + Fv[i]) / mau
    u = np.zeros(N + 1)
    u[N] = (A[N] * be[N] + Fv[N]) / (B[N] - A[N] * al[N])
    for i in range(N - 1, -1, -1):
        u[i] = al[i + 1] * u[i + 1] + be[i + 1]

    out(f"\n  α_1 = {fm(C[0])}/{fm(B[0])} = {fm(al[1])} ,   β_1 = {fm(Fv[0])}/{fm(B[0])} = {fm(be[1])}")
    out("\n  Bảng hệ số truy đuổi (truy đuổi xuôi):")
    out(f"  {'i':>3} {'α_i':>14} {'β_i':>14}")
    out("  " + "-" * 32)
    for i in range(1, N + 1):
        out(f"  {i:>3} {al[i]:>14.{w}f} {be[i]:>14.{w}f}")
    if A[N] == 0:
        out(f"\n  u_{N} = {fm(u[N])}  (điều kiện biên loại 1)")
    else:
        out(f"\n  u_{N} = ({fm(A[N])}*({be[N]:.{w}f}) + ({fm(Fv[N])})) / "
            f"({fm(B[N])} - {fm(A[N])}*{fm(al[N])}) = {fm(u[N])}")

    # ------------------------------------------------------------------
    out("\nBƯỚC 7. BẢNG KẾT QUẢ")
    out(f"  {'i':>3} {'x_i':>8} {'u_i':>16}")
    out("  " + "-" * 29)
    for i in range(N + 1):
        out(f"  {i:>3} {x[i]:>8.2f} {u[i]:>16.{w}f}")

    # kiểm tra lại bằng giải trực tiếp
    M = np.zeros((N + 1, N + 1))
    for i in range(N + 1):
        M[i, i] = -B[i]
        if i > 0: M[i, i - 1] = A[i]
        if i < N: M[i, i + 1] = C[i]
    u_kt = np.linalg.solve(M, -Fv)
    out(f"\n  Kiểm tra: sai khác với giải trực tiếp (numpy) = {np.abs(u - u_kt).max():.2e}")
    out("  Nhận xét: lược đồ sai phân có độ chính xác O(h^2).")
    out(f"\n  (Đã lưu vào file ket_qua_cau_{cau}.txt)")
    out.dong()
    return x, u


# =====================================================================
#                    NHẬP DỮ LIỆU TRỰC TIẾP TRÊN TERMINAL
# =====================================================================
def hoi(cau_hoi, mac_dinh=None):
    goi_y = f" [Enter = {mac_dinh}]" if mac_dinh is not None else ""
    while True:
        dau = " " if cau_hoi.endswith("=") else ": "
        s = input(f"{cau_hoi}{goi_y}{dau}").strip().replace("^", "**")
        if s == "" and mac_dinh is not None:
            return str(mac_dinh)
        if s != "":
            return s


def hoi_so(cau_hoi, mac_dinh=None):
    """Nhận số, cho phép viết 1/2, pi, sqrt(2), -1.15 ..."""
    while True:
        s = hoi(cau_hoi, mac_dinh)
        try:
            return float(eval(s, {"__builtins__": {}}, _NS))
        except Exception:
            print("   ! Không đọc được số, nhập lại.")


def hoi_ham(ten, mac_dinh=None):
    while True:
        s = hoi(f"  {ten}(x) =", mac_dinh)
        try:
            tao_ham(s)(0.5)          # thử tính để bắt lỗi gõ sai
            return s
        except Exception as e:
            print(f"   ! Biểu thức lỗi ({e}). Viết kiểu Python: x**2 + 1, 1.25*x*exp(-x**2), cos(x) ...")


def hoi_bien(ten, diem):
    print(f"\n  Điều kiện biên {ten} tại x = {diem:g}:")
    print("     1) Loại 1:  u(x) = g")
    print("     2) Loại 2:  u'(x) = g")
    print("     3) Loại 3:  u'(x) + c*u(x) = g     (ví dụ u'(0) - 2u(0) = -1  ->  c = -2, g = -1)")
    while True:
        loai = hoi("     Chọn loại (1/2/3)")
        if loai in ("1", "2", "3"):
            break
        print("   ! Chỉ nhập 1, 2 hoặc 3.")
    if loai == "1":
        g = hoi_so(f"     u({diem:g}) =")
        return (0, 1, g)
    if loai == "2":
        g = hoi_so(f"     u'({diem:g}) =")
        return (1, 0, g)
    c = hoi_so("     c =")
    g = hoi_so("     g =")
    return (1, c, g)


def nhap_tu_terminal():
    print("\n--- NHẬP ĐỀ BÀI:  [p(x)u'(x)]' - q(x)u(x) = -f(x) ---")
    print("  (Viết hàm: x^2 hoặc x**2 là x bình phương, nhân phải có dấu *, dùng được exp, sin, cos, log, sqrt, pi)")
    p = hoi_ham("p")
    q = hoi_ham("q")
    f = hoi_ham("f")
    while True:
        a = hoi_so("  a (đầu trái)")
        b = hoi_so("  b (đầu phải)")
        h = hoi_so("  h (bước lưới)", 0.1)
        if b <= a or h <= 0:
            print("   ! Cần a < b và h > 0.")
            continue
        N = (b - a) / h
        if abs(N - round(N)) > 1e-9:
            print(f"   ! (b - a)/h = {N:g} không nguyên, chọn lại h.")
            continue
        break
    bc_trai = hoi_bien("trái", a)
    bc_phai = hoi_bien("phải", b)
    return dict(p=p, q=q, f=f, a=a, b=b, h=h, bc_trai=bc_trai, bc_phai=bc_phai)


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8")     # để Windows in được tiếng Việt
    except Exception:
        pass
    if len(sys.argv) > 1:                            # python giai_bai_toan_bien.py c
        giai(sys.argv[1], DU_LIEU[sys.argv[1]])
        return
    while True:
        print("\n" + "=" * 60)
        print("  GIẢI BÀI TOÁN BIÊN BẰNG PHƯƠNG PHÁP SAI PHÂN")
        print("=" * 60)
        print("  Đề có sẵn: " + ", ".join(DU_LIEU.keys()))
        chon = input("  Gõ tên đề có sẵn để giải, hoặc Enter để NHẬP ĐỀ MỚI: ").strip()
        if chon in DU_LIEU:
            ten, d = chon, DU_LIEU[chon]
        else:
            d = nhap_tu_terminal()
            ten = hoi("\n  Đặt tên cho bài này (dùng để đặt tên file kết quả)", "bai_moi")
        print()
        giai(ten, d)
        if input("\n  Giải bài khác? (y/n) [Enter = n]: ").strip().lower() != "y":
            break


if __name__ == "__main__":
    main()
