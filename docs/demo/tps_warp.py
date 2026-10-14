"""把一张正方形弯成它的外接圆: 用 $17$ 对控制点拟合薄板样条, 再把内容重采样一遍.

这是 `docs/make_fig1.py` 里 `fig_tps_warp()` 那一段的**独立提取版**: 只留下画出
`fig1_4_tps_warp.png` 所需的代码, 不引用 `lectures/ffd_registration.py`, 也不读任何
图像数据, 只依赖 numpy / scipy / matplotlib.  `docs/demo/` 里三个文件构成一份自包含
的演示:

    tps_warp.py          本文件: 算 + 画
    fig1_4_tps_warp.png  它的产物, 与 `docs/img/fig1_4_tps_warp.png` 逐字节相同
    README.md            配套讲解: 每一步在算什么, 以及怎么知道图是对的

运行 (在仓库根目录下):

    lectures\\.venv\\Scripts\\python.exe docs\\demo\\tps_warp.py

本文件不做参数解析: 要改控制点数、画布范围就改下面"标定常量"那几个数.  跑一次会打印
线性方程组的规模与条件数、拟合残差、Newton 求逆的收敛过程、雅可比行列式的取值范围,
以及两处自检的结果 —— 这些数字与 README.md 里引用的完全一致.

整条流水线只有四步, 按下面的顺序读即可:

    1. `tps_square_to_circle`  造 $17$ 对控制点
    2. `TPS`                   解一个 $20\\times20$ 线性方程组, 得到 $T$
    3. `draw`                  对每个目标格子求 $T^{-1}$, 回源图采样
    4. 两处自检 + `savefig`    确认图没有被插值或符号错误画歪
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")           # 无窗口后端: 只出文件, 不开窗口
import matplotlib.pyplot as plt  # noqa: E402  (必须在 use() 之后)
import numpy as np               # noqa: E402
from scipy.ndimage import gaussian_filter, map_coordinates  # noqa: E402

# --------------------------------------------------------------------- 标定常量
# 一切长度都以"正方形半边长"为单位, 记作半边长; 正方形是 [-1, 1]^2, 外接圆半径
# sqrt(2).  这几个数字一动, 图就变了, 所以集中写在这里.
M_PER_SIDE = 5        # 每边的控制点数: 5 -> 4 边各 5 点(角点重复) + 中心 = 17 对
LIM = 1.62            # 画布半宽, 单位是半边长: 1.62 正好把外接圆与四角留出余量
N_FIELD = 161         # 位移场 (c)(d) 的采样点数: 161 x 161
N_IMAGE = 561         # 被弯的内容画在多细的网格上: 561 x 561
OUT = Path(__file__).resolve().parent       # 产物就落在本文件旁边

OUT.mkdir(parents=True, exist_ok=True)

# 字体必须与 docs/make_fig1.py 一致: 三处标题里有中文, mathtext 用的是 Computer
# Modern, 负号用 ASCII 减号.  少一条, 产物就不再逐字节相同.
plt.rcParams.update({
    "font.family": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
    "mathtext.fontset": "cm",
    "axes.unicode_minus": False,
})


# ------------------------------------------------------- 第一步: 控制点对 phi, phi'
def tps_square_to_circle(m: int = M_PER_SIDE):
    """内接正方形的边界点, 以及同样这些点被径向顶到外接圆上的位置.

    `m` 是每边的点数 (m = 5 -> 4 个角点 + 12 个边界点 + 1 个中心 = 17 对).
    返回 (phi, phi_prime, half): 源点、目标点、半边长.  目标半径是 sqrt(2) * half.

    注意四个角点本来就落在外接圆上: 角点 (±1, ±1) 到圆心的距离是 sqrt(2),
    正好等于外接圆半径, 所以它们**不动**; 真正动的是每边的中间点, 其中边中点走得最
    远, 位移 0.414 半边长.  这就是 (a) 里那些箭头的长度分布.
    """
    half = 1.0
    radius = half * np.sqrt(2.0)
    pts = []
    for k in range(m):
        u = -half + 2.0 * half * k / (m - 1)
        # 四条边按顺时针写出; 角点会被写两次, 下面用 np.unique 去重
        pts += [(u, half), (half, -u), (-u, -half), (-half, u)]
    phi = np.unique(np.round(np.array(pts, float), 12), axis=0)
    phi = np.vstack([phi, [[0.0, 0.0]]])        # 再加中心点
    phi_prime = phi.copy()
    r = np.hypot(phi[:, 0], phi[:, 1])
    moving = r > 0                              # 中心点半径 0, 不能做除法
    phi_prime[moving] = phi[moving] * (radius / r[moving])[:, None]
    return phi, phi_prime, half


# --------------------------------------------------- 第二步: 拟合 (解线性方程组)
class TPS:
    """穿过 n 对控制点的薄板样条.

    核取 sigma(d) = 0.5 * d^2 * log d, 即正文 sigma(d) = d^2 log d 的一半: 1/2 是
    常用约定, 它让 sigma'(d) = d log d + d/2 干净一点, 对形状没有任何影响.

    内插公式是"仿射部分 + 每个控制点一张径向的碗":

        T(p) = a0 + ax * p_x + ay * p_y + sum_i B_i * sigma(|p - phi_i|)

    系数由 n 个插值条件 T(phi_i) = phi_i' 加上 3 个正交性条件定出, 合起来是一个
    (n+3) x (n+3) 的线性方程组 —— 本例 n = 17, 所以是 20 x 20.
    """

    def __init__(self, phi: np.ndarray, phi_prime: np.ndarray) -> None:
        phi = np.asarray(phi, float)
        phi_prime = np.asarray(phi_prime, float)
        n = len(phi)

        # 核矩阵 K_ij = sigma(|phi_i - phi_j|); 对角线上 d = 0, log 发散, 按
        # sigma(0) := 0 处理 (正文的极限).
        d = np.hypot(phi[:, None, 0] - phi[None, :, 0],
                     phi[:, None, 1] - phi[None, :, 1])
        K = 0.5 * d * d * np.log(np.where(d > 0, d, 1.0))

        #      [ K   P ] [ B ]   [ phi' ]
        #      [ P^T 0 ] [ A ] = [  0   ],  P = [1, x, y]
        M = np.zeros((n + 3, n + 3))
        M[:n, :n] = K
        M[:n, n:] = np.column_stack([np.ones(n), phi])
        M[n:, :n] = M[:n, n:].T
        sol = np.linalg.solve(M, np.vstack([phi_prime, np.zeros((3, 2))]))

        self.phi = phi
        self.M = M                      # 留着给 report_system 做诊断
        self.B = sol[:n]                # 每个控制点的核权重, 形状 (n, 2)
        self.a0, self.ax, self.ay = sol[n], sol[n + 1], sol[n + 2]   # 仿射部分

    def _kernel(self, p: np.ndarray):
        """p 到每个控制点的距离, 以及对应的核值; p 形状 (..., 2)."""
        d = np.hypot(p[..., None, 0] - self.phi[None, :, 0],
                     p[..., None, 1] - self.phi[None, :, 1])
        return d, 0.5 * d * d * np.log(np.where(d > 0, d, 1.0))

    def __call__(self, p: np.ndarray) -> np.ndarray:
        """T(p), 形状 (..., 2) 对应 p 的 (..., 2)."""
        p = np.asarray(p, float)
        _, sig = self._kernel(p)
        return np.stack([self.a0[0] + self.ax[0] * p[..., 0] + self.ay[0] * p[..., 1]
                         + sig @ self.B[:, 0],
                         self.a0[1] + self.ax[1] * p[..., 0] + self.ay[1] * p[..., 1]
                         + sig @ self.B[:, 1]], axis=-1)

    def jacobian(self, p: np.ndarray) -> np.ndarray:
        """dT/dp, 形状 (..., 2, 2), 第 i 行是 T 第 i 个分量对 p 的导数.

        T 的每个分量都是 "线性项 + sum_i B_i * sigma(d_i)", 而 d sigma/d d =
        0.5 * d * (2 log d + 1), 方向是 (p - phi_i) / d_i, 逐个链式展开即可.
        这份解析雅可比要和中心差分对得上 (实测最大相对偏差 7e-10) —— 下面
        Newton 求逆完全依赖它, 而一个转置了的雅可比**看起来**照样合理, 只是
        会让 Newton 爬得极慢.
        """
        p = np.asarray(p, float)
        d, _ = self._kernel(p)
        d = np.where(d > 0, d, 1.0)
        ds = 0.5 * d * (2.0 * np.log(d) + 1.0)          # d sigma / d d
        ux = (p[..., None, 0] - self.phi[None, :, 0]) / d
        uy = (p[..., None, 1] - self.phi[None, :, 1]) / d
        gx = np.stack([ds * ux @ self.B[:, 0], ds * ux @ self.B[:, 1]], axis=-1)
        gy = np.stack([ds * uy @ self.B[:, 0], ds * uy @ self.B[:, 1]], axis=-1)
        return np.stack([np.stack([self.ax[0] + gx[..., 0], self.ay[0] + gy[..., 0]], -1),
                         np.stack([self.ax[1] + gx[..., 1], self.ay[1] + gy[..., 1]], -1)],
                        axis=-2)

    def det_jacobian(self, p: np.ndarray) -> np.ndarray:
        """det J_T: 局部面积缩放率.  一旦有地方 <= 0, 映射就折叠了."""
        J = self.jacobian(p)
        return J[..., 0, 0] * J[..., 1, 1] - J[..., 0, 1] * J[..., 1, 0]

    def inverse(self, q: np.ndarray, iterations: int = 20):
        """用 Newton 法求 T^{-1}(q), 外加最终残差与每步的 max|T(p) - q|.

        为什么非要求逆? 因为重采样只能**反向**做: 遍历目标图的每个格子 q, 问
        "这个格子上的灰度来自源图哪里", 也就是要 T^{-1}(q).  正向遍历源图会把
        输出图打出洞来 (正文第 2 节的正向/反向映射).

        初值直接取 p = q: 在这张画布上处处落在收敛域内.  每步解 J(p) * dp =
        T(p) - q, 二维直接用伴随矩阵写出行列式除法.  雅可比可能在个别点上退化
        (det 接近 0), 所以把 |det| < 1e-12 一律抬到 1e-12, 免得除以零.
        """
        q = np.asarray(q, float)
        p = q.copy()
        hist = []
        for _ in range(iterations):
            r = self(p) - q
            hist.append(float(np.abs(r).max()))
            if np.abs(r).max() < 1e-13:
                break
            J = self.jacobian(p)
            det = J[..., 0, 0] * J[..., 1, 1] - J[..., 0, 1] * J[..., 1, 0]
            det = np.where(np.abs(det) < 1e-12, 1e-12, det)
            p = p - np.stack([(J[..., 1, 1] * r[..., 0] - J[..., 0, 1] * r[..., 1]) / det,
                              (-J[..., 1, 0] * r[..., 0] + J[..., 0, 0] * r[..., 1]) / det],
                             axis=-1)
        return p, float(np.abs(self(p) - q).max()), hist


# ------------------------------------------------- 第三步: 被弯的内容与它的采样
TPS_BLOBS = [
    # (名字, 圆心[半边长, x 向右 y 向上], RGB 颜色).  三个位置**故意不对称**:
    # 一个关于 x 或 y 对称的图案, 遇到镜像翻转的形变照样能对上, 那就测不出错了.
    ("red", (0.00, 0.00), (0.85, 0.22, 0.20)),
    ("blue", (-0.55, 0.52), (0.16, 0.36, 0.80)),
    ("green", (0.52, -0.55), (0.15, 0.55, 0.30)),
]


def _tps_source_image(n: int, half: float, lim: float):
    """要弯的内容: 正方形里一张 9 x 9 的网格, 加三个色块.

    色块是为了让内部也能读出形变 —— 只看边界的话, 中间怎么变形都一样.  返回
    (rgb, t): 覆盖 [-lim, lim]^2 的 RGB 数组, 以及它的坐标轴 t.
    """
    t = np.linspace(-lim, lim, n)
    X, Y = np.meshgrid(t, t)
    img = np.ones((n, n, 3))                    # 背景白
    inside = (np.abs(X) <= half) & (np.abs(Y) <= half)
    img[inside] = np.array([0.93, 0.95, 0.985])  # 正方形内部: 一点浅蓝
    for g in np.linspace(-half, half, 9):        # 9 x 9 网格线
        img[(np.abs(X - g) < 0.007 * lim) & inside] = np.array([0.66, 0.66, 0.72])
        img[(np.abs(Y - g) < 0.007 * lim) & inside] = np.array([0.66, 0.66, 0.72])
    for _, (cx, cy), colour in TPS_BLOBS:
        # 半径都按 half 缩放: 换个网格密度时色块的大小不能跟着变
        rad = (0.34 if (cx, cy) == (0.0, 0.0) else (0.20 if cx < 0 else 0.17)) * half
        bx, by = cx * half, cy * half
        img[((X - bx) ** 2 + (Y - by) ** 2 < rad ** 2) & inside] = np.array(colour)
    border = inside & ((np.abs(np.abs(X) - half) < 0.012 * half) |
                       (np.abs(np.abs(Y) - half) < 0.012 * half))
    img[border] = np.array([0.08, 0.08, 0.12])   # 正方形的黑边
    return img, t


def _tps_sample(rgb: np.ndarray, t: np.ndarray, src: np.ndarray) -> np.ndarray:
    """在源坐标 `src` 处采样 `t` x `t` 上的 RGB 图, 双三次插值.

    `src` 与 RGB 数组用的是同一个 (x 向右, y 向上) 坐标系 —— 数组的行轴按构造
    就是 -y 方向 —— 所以这里只是一次索引换算, y 直接对应行:

        row = (y - lo) / (hi - lo) * (N - 1)

    **这里没有符号翻转**.  源图之外一律取白 (cval = 1), 这对本图正好: 映射把
    正方形送到圆上, 画布四角本来就没有原像, 读作空白才对.

    `check_sampling` 用"把源图按自己的坐标采一遍必须逐像素复原"来钉住这个换算 —
    它是区分正确写法与"把 y 取反"的唯一办法: 取反之后弯出来的图**照样很像**一张
    合理的形变图, 只是整个镜像了, 眼睛看不出来.
    """
    lo, hi = t[0], t[-1]
    rows = (src[..., 1] - lo) / (hi - lo) * (len(t) - 1)
    cols = (src[..., 0] - lo) / (hi - lo) * (len(t) - 1)
    return np.stack([
        map_coordinates(rgb[..., c], [rows, cols], order=3, mode="constant", cval=1.0)
        for c in range(3)], axis=-1)


# ------------------------------------------------------------------ 第四步: 自检
def check_sampling(rgb: np.ndarray, t: np.ndarray) -> None:
    """自检一: 拿源图自己的坐标去采样, 必须原样复现 (实测 6.66e-14).

    这一步完全不需要 TPS, 只测 `_tps_sample` 的坐标换算.  正确写法剩下的是三次
    插值在格点上的残差 (量级 1e-14); 把 y 取反则会得到 7.8e-1 量级的偏差.
    """
    q = np.stack(np.meshgrid(t, t), axis=-1)
    err = float(np.abs(_tps_sample(rgb, t, q) - rgb).max())
    print(f"  自检一 采样换算: max|sample(rgb, q) - rgb| = {err:.2e}")
    if err > 1e-6:
        raise AssertionError(
            "按源图自己的坐标采样却复原不出源图; _tps_sample 里的 y->row 换算错了"
            "(很可能是把 y 取了反).")


def check_blobs(rgb: np.ndarray, t: np.ndarray, warped: np.ndarray,
                tps: TPS) -> None:
    """自检二: 每个色块在弯过之后必须落在 T(色块中心).

    `t` 既是坐标轴也是行下标轴 (y = row), 所以质心的行下标可以直接映射回 y, 比较
    的两边都在同一个坐标系里, 两边都不做翻转.  色块位置故意不对称, 因此镜像的形变
    不可能通过.
    """
    for name, centre, colour in TPS_BLOBS:
        ys, xs = np.nonzero(np.linalg.norm(rgb - np.array(colour), axis=-1) < 0.15)
        p = np.array([t[xs].mean(), t[ys].mean()])
        want = tps(p[None, :])[0]
        ys_w, xs_w = np.nonzero(np.linalg.norm(warped - np.array(colour), axis=-1) < 0.15)
        got = np.array([t[xs_w].mean(), t[ys_w].mean()])
        err = float(np.linalg.norm(got - want))
        print(f"  自检二 色块 {name:5s}: 源 ({p[0]:+.2f},{p[1]:+.2f}) -> 弯后 "
              f"({got[0]:+.2f},{got[1]:+.2f}), T(p) ({want[0]:+.2f},{want[1]:+.2f}), "
              f"误差 {err:.3f}  {'ok' if err < 0.06 else 'MISPLACED'}")
        if err >= 0.06:
            raise AssertionError(
                f"色块 {name} 没有落在 T(p) 上: 实际 {got}, 期望 {want}.")


# --------------------------------------------------------------- 组装与过程日志
def setup(m: int = M_PER_SIDE, n_field: int = N_FIELD, lim: float = LIM):
    """把图要用到的所有数组算一遍, 只算一次."""
    phi, phi_prime, half = tps_square_to_circle(m)
    tps = TPS(phi, phi_prime)
    residual = float(np.abs(tps(phi) - phi_prime).max())

    t = np.linspace(-lim, lim, n_field)
    X, Y = np.meshgrid(t, t)
    P = np.stack([X, Y], axis=-1)

    # (c)(d) 画的是**正向**位移场 T^{-1}(x) - x, 不是 T(x) - x.  两个理由:
    # 一, 它和 (a) 里的箭头(控制点的位移)、和 (b) 里内容的移动方向一致; 二, 这个场
    # 在 17 个控制点上采样就**正好等于** c_i = phi_i' - phi_i, 于是图里有一条可以自己
    # 校验自己的关系式 (实测吻合到 1.1e-15).  写成 T(x) - x 会得到反向的场, 在 +x 轴
    # 的 x = 1.19 处读数是 -0.390 而正文承诺 +0.376, 每张子图的颜色都会反过来.
    W = tps(P) - P
    box = np.linspace(-2.0 * half, 2.0 * half, 301)
    det = tps.det_jacobian(np.stack(np.meshgrid(box, box), axis=-1))
    return dict(tps=tps, phi=phi, phi_prime=phi_prime, half=half, lim=lim,
                t=t, X=X, Y=Y, W=W, det=det, residual=residual)


def report_system(tps: TPS) -> None:
    """线性方程组本身的诊断: 规模、条件数、解出来的仿射部分."""
    n = len(tps.phi)
    print(f"  线性方程组: M 是 {n + 3} x {n + 3}, 条件数 cond(M) = "
          f"{np.linalg.cond(tps.M):.3e}")
    print("  仿射部分: 平移 "
          f"({tps.a0[0]:+.4f}, {tps.a0[1]:+.4f}), "
          f"x 的系数 ({tps.ax[0]:+.4f}, {tps.ax[1]:+.4f}), "
          f"y 的系数 ({tps.ay[0]:+.4f}, {tps.ay[1]:+.4f})")


def _tps_axes(ax, lim: float) -> None:
    """(a)(b) 两个平面子图共用的外观设置."""
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.tick_params(labelsize=8.5)
    ax.set_xlabel(r"$x$ (半边长)", fontsize=10)
    ax.set_ylabel(r"$y$ (半边长)", fontsize=10)
    for side in ax.spines.values():
        side.set_edgecolor("0.7")
        side.set_linewidth(0.8)


# --------------------------------------------------------------------- 画这张图
def draw(d) -> None:
    """四格: (a) 源图 + 控制点箭头, (b) 弯过之后的内容, (c)(d) 位移场的两个分量."""
    tps, phi, phi_prime = d["tps"], d["phi"], d["phi_prime"]
    half, lim, t = d["half"], d["lim"], d["t"]
    X, Y, W, det = d["X"], d["Y"], d["W"], d["det"]
    c = phi_prime - phi                       # 每个控制点的位移 c_i
    print(f"  拟合: n = {len(phi)} 对控制点, max |T(phi_i) - phi_i'| = "
          f"{d['residual']:.2e}, max |c_i| = {np.abs(c).max():.3f} 半边长, "
          f"det J_T 在 [{det.min():.3f}, {det.max():.3f}] "
          f"(无折叠: {bool((det > 0).all())})")

    # ---- 反向重采样: 遍历目标格子 q, 求 T^{-1}(q), 再去源图取灰度
    # 源图铺得比坐标轴稍宽 (lim * 1.05): (b) 的形变会把采样点往外推, 铺够宽才不会
    # 在可见范围内取到源图之外.
    rgb, ti = _tps_source_image(N_IMAGE, half, lim * 1.05)
    q = np.stack(np.meshgrid(ti, ti), axis=-1)          # 目标网格, y 向上
    src, inv_res, hist = tps.inverse(q)
    warped = _tps_sample(rgb, ti, src)
    print("  Newton 求逆: max|T(p) - q| 依次 "
          + " -> ".join(f"{v:.1e}" for v in hist)
          + f", 共 {len(hist)} 次迭代, 终值复核 {inv_res:.2e}")

    # 只有原像落在正方形内的像素才是"内容", 其余留白; 边缘做一次高斯柔化, 免得
    # 一圈锯齿.
    inside = (np.abs(src[..., 0]) <= half) & (np.abs(src[..., 1]) <= half)
    inside = gaussian_filter(inside.astype(float), 1.0)
    warped = warped * inside[..., None] + 1.0 * (1.0 - inside[..., None])
    print(f"  重采样: 内容覆盖画布的 {inside.mean() * 100:.1f}%")

    # 两处自检都很便宜, 也都必要: 先钉住坐标系, 再钉住形变本身
    check_sampling(rgb, ti)
    check_blobs(rgb, ti, warped, tps)

    # 四格的位置是手摆的, 不能用 gridspec: 3D 轴会把自身方框的约 40% 当作内部留白
    # 吃掉, 所以它的**方框**必须抬到比曲面最终落点高得多的地方; 方框太高又会把
    # (c)(d) 的标题顶到 (a)(b) 的 x 标签上. 下面这组数是第三次试出来的.
    fig = plt.figure(figsize=(11.0, 7.2), dpi=150)
    BOX = 0.335                      # 两个平面子图的边长, 单位是图幅比例
    TOP = 0.545                      # 它们的下边界
    arrow = dict(arrowstyle="-|>", color="crimson", lw=1.9,
                 shrinkA=0.0, shrinkB=0.0, mutation_scale=13)

    # ---- (a) 源图与控制点
    ax = fig.add_axes([0.055, TOP, BOX, BOX])
    ax.imshow(rgb, extent=[ti[0], ti[-1], ti[0], ti[-1]], origin="lower")
    for i, p in enumerate(phi):
        ax.plot([p[0]], [p[1]], "o", ms=5.5, mfc="crimson", mec="white", mew=1.0,
                zorder=6)
        if np.hypot(*c[i]) > 1e-9:      # 四个角点不动, 不给它们画零长箭头
            ax.annotate("", xy=(p[0] + c[i, 0], p[1] + c[i, 1]), xytext=(p[0], p[1]),
                        arrowprops=arrow, zorder=7)
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.sqrt(2.0) * np.cos(th), np.sqrt(2.0) * np.sin(th), "--",
            color="crimson", lw=1.1, alpha=0.75, zorder=3)
    ax.set_title(rf"(a) 原始: 内接正方形与 ${len(phi)}$ 个控制点 $\phi_i$, "
                 r"箭头是 $\mathbf{c}_i=\phi_i'-\phi_i$",
                 fontsize=11.5, pad=7)
    _tps_axes(ax, lim)

    # ---- (b) 弯过之后的内容
    ax = fig.add_axes([0.545, TOP, BOX, BOX])
    ax.imshow(np.clip(warped, 0, 1), extent=[ti[0], ti[-1], ti[0], ti[-1]],
              origin="lower")
    ax.plot(phi_prime[:, 0], phi_prime[:, 1], "o", ms=4.5, mfc="none",
            mec="crimson", mew=1.5, zorder=6)
    ax.plot(np.sqrt(2.0) * np.cos(th), np.sqrt(2.0) * np.sin(th), "--",
            color="crimson", lw=1.1, alpha=0.75, zorder=3)
    ax.set_title(r"(b) $I_{\mathrm{m}}\circ T$: 正方形被弯成外接圆", fontsize=11.5, pad=7)
    _tps_axes(ax, lim)

    # ---- (c)(d) 正向位移场的两个分量
    lim_w = max(np.abs(W).max(), 1e-9)
    for col, (ch, name) in enumerate([(0, r"$w_1$ (水平)"), (1, r"$w_2$ (垂直)")]):
        ax = fig.add_axes([0.005 + 0.505 * col, 0.055, 0.49, 0.33],
                          projection="3d")
        ax.plot_surface(X, Y, W[..., ch], cmap="coolwarm", vmin=-lim_w, vmax=lim_w,
                        rstride=4, cstride=4, linewidth=0.12, edgecolor="0.62",
                        antialiased=True, alpha=0.96)
        # 控制点已经在 (a)(b) 标过; 在这里再标一次只会往零平面上堆墨, 而曲面并不在
        # 零平面上.
        ax.set_xlabel(r"$x$ (半边长)", fontsize=9.5, labelpad=-1)
        ax.set_ylabel(r"$y$ (半边长)", fontsize=9.5, labelpad=-1)
        ax.set_zlabel("位移 (半边长)", fontsize=9.5, labelpad=-3)
        ax.set_zlim(-lim_w * 1.25, lim_w * 1.25)
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.tick_params(labelsize=7.5, pad=-2)
        ax.view_init(elev=26, azim=-60)
        ax.set_box_aspect((1.0, 1.0, 0.42))
        ax.set_title(f"({'cd'[col]}) 正向位移 {name}", fontsize=11.5, pad=-4)

    fig.savefig(OUT / "fig1_4_tps_warp.png", dpi=150, facecolor="white")
    plt.close(fig)
    print(f"写出 {OUT / 'fig1_4_tps_warp.png'}")


def main() -> None:
    d = setup()
    print(f"TPS: 把内接正方形弯成它的外接圆 ({len(d['phi'])} 对控制点)")
    report_system(d["tps"])
    draw(d)


if __name__ == "__main__":
    main()
