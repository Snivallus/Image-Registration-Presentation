"""Free-form deformation (FFD) by hand: control point displacements -> warped image.

Convention (`materials/notation_guide.md` 1.5), BACKWARD mapping: for each target
pixel we work out where to sample the source image, so the coordinates carry the
displacement and no inverse deformation is ever formed.

Frame: pixel (row, col) sits at (x, y) = (col, H - row), i.e. x runs right along
the column index and y runs up against the row index, so the image occupies the
first quadrant and a positive angle is counterclockwise. Channel 0 of every
coordinate/displacement array is x, channel 1 is y (up-positive: a downward
motion is negative). Images are read from disk as they are -- the index <->
coordinate conversion happens inside `interpolate` alone.

The control lattice is dense and covers exactly I_Phi = {-1, ..., n+1} per axis:
anchor (ix, iy) lives at `lattice[RING + iy, RING + ix]` and sits at
(ix*hx, iy*hy), so its axis 0 runs from the bottom of the image upwards; every
entry is a free parameter -- there is no default-to-zero escape hatch for
out-of-range indices, so a border pixel always reaches its full 4x4 support.

The per-pixel loop is deliberate: this script is the naive baseline that
`deck/ppt/code/ffd_registration.py` is benchmarked against in the project README.
"""

import numpy as np
import matplotlib
matplotlib.use('TkAgg') # 可交互
import matplotlib.pyplot as plt
matplotlib.rc("font",family='YouYuan') # 显示中文字体
from PIL import Image

RING = 1
"""外圈控制点数 (每侧). 与 notation_guide.md 1.4 的 I_Phi 定义一致."""


def interpolate(image, indices, method="bilinear"):
    """
    Interpolation function to calculate grayscale values at given indices in the image.

    Parameters:
        image (np.ndarray): Input image as a 2D array, indexed [row, col].
        indices (np.ndarray): Image-like 3D array of coordinates,
            indices[..., 0] = x (column direction, rightwards),
            indices[..., 1] = y (upwards; see notation_guide.md 1.5).
        method (str): Interpolation method ("nearest", "bilinear", or "bicubic").

    Returns:
        np.ndarray: Interpolated grayscale values in the shape of the input indices array.

    像素 (row, col) 的位置是 (x, y) = (col, H - row), 所以把 y 换回行坐标
    s = H - y 之后, 采样逻辑与"行向下"的版本逐字相同.
    """
    original_height, original_width = image.shape

    # 坐标通道 0 是 x (列), 通道 1 是 y (向上); 见 notation_guide.md 1.5
    x, y = indices[..., 0].ravel(), indices[..., 1].ravel()
    y = original_height - y          # y 向上 -> 行坐标

    if method == "nearest":
        y_nearest = np.clip(np.round(y).astype(int), 0, original_height - 1)
        x_nearest = np.clip(np.round(x).astype(int), 0, original_width - 1)
        result = image[y_nearest, x_nearest]

    elif method == "bilinear":
        y0 = np.clip(np.floor(y).astype(int), 0, original_height - 1)
        x0 = np.clip(np.floor(x).astype(int), 0, original_width - 1)
        y1 = np.clip(y0 + 1, 0, original_height - 1)
        x1 = np.clip(x0 + 1, 0, original_width - 1)

        fy = y - y0
        fx = x - x0

        I11 = image[y0, x0]
        I12 = image[y0, x1]
        I21 = image[y1, x0]
        I22 = image[y1, x1]

        result = (
            I11 * (1 - fx) * (1 - fy) +
            I12 * fx * (1 - fy) +
            I21 * (1 - fx) * fy +
            I22 * fx * fy
        )

    elif method == "bicubic":
        def cubic_weight(t):
            abs_t = np.abs(t)
            return np.where(
                abs_t <= 1,
                1.5 * abs_t**3 - 2.5 * abs_t**2 + 1,
                np.where(
                    (1 < abs_t) & (abs_t < 2),
                    -0.5 * abs_t**3 + 2.5 * abs_t**2 - 4 * abs_t + 2,
                    0
                )
            )

        y0 = np.floor(y).astype(int)
        x0 = np.floor(x).astype(int)

        result = np.zeros(len(x))
        for m in range(-1, 3):
            for n in range(-1, 3):
                y_idx = np.clip(y0 + m, 0, original_height - 1)
                x_idx = np.clip(x0 + n, 0, original_width - 1)
                weights = cubic_weight(y - (y0 + m)) * cubic_weight(x - (x0 + n))
                result += image[y_idx, x_idx] * weights

        result = np.clip(result, 0, 255)

    else:
        raise ValueError("Invalid interpolation method. Choose 'nearest', 'bilinear', or 'bicubic'.")

    # Reshape the result to match the shape of indices array
    return result.reshape(indices.shape[:2])


def beta(u):
    """
    Compute the B-spline basis functions for u, where u ∈ [0, 1).

    与 `1999` 行 50 以及 `deck/ppt/code/ffd_registration.py::cubic_bspline_weights` 一致:
    四个权重之和恒为 1, 这正是 FFD 能精确表示平移的原因.
    """
    beta = np.zeros(4)
    beta[0] = (1 - u)**3 / 6
    beta[1] = (3 * u**3 - 6 * u**2 + 4) / 6
    beta[2] = (-3 * u**3 + 3 * u**2 + 3 * u + 1) / 6
    beta[3] = u**3 / 6
    return beta


def inversely_transform_image_ffd(image, n_cells_x, n_cells_y, lattice, interpolation_method="bilinear"):
    """
    Deform `image` by a B-spline FFD given as a control lattice (backward mapping).

    Parameters:
        image (np.ndarray): source image, indexed [row, col].
        n_cells_x, n_cells_y (int): number of B-spline cells along x and y; the
            lattice then has n_cells + 3 anchors per axis.
        lattice (np.ndarray): shape (n_cells_y + 3, n_cells_x + 3, 2) displacements
            in pixels; lattice[RING + iy, RING + ix] = (dx, dy) of anchor (ix, iy),
            which sits at (ix*hx, iy*hy) -- axis 0 runs with +y, i.e. upwards.
            Channel 0 is dx, channel 1 is dy (up-positive).
        interpolation_method (str): passed to `interpolate`.

    Returns:
        np.ndarray: the deformed image, same shape as the input.
    """
    height, width = image.shape
    assert lattice.shape == (n_cells_y + 3, n_cells_x + 3, 2), (
        f"lattice must be (n_cells_y+3, n_cells_x+3, 2), got {lattice.shape}"
    )

    ly = height / n_cells_y  # 单元高
    lx = width / n_cells_x   # 单元宽

    # 源坐标: coords[row, col] = (x, y), 通道 0 是 x, y 向上 (notation_guide.md 1.5)
    rows, cols = np.meshgrid(np.arange(height), np.arange(width), indexing="ij")
    coords = np.stack((cols.ravel(), (height - rows).ravel()), axis=-1)
    coords = coords.reshape((height, width, 2)).astype(np.float64)

    for col in range(width):  # 逐像素: 这是刻意保留的朴素基线
        ix = int(np.floor(col / lx)) - 1
        u = (col / lx) - np.floor(col / lx)
        beta_u = beta(u)

        for row in range(height):
            yy = height - row                       # 像素 (row) 的 y 坐标
            iy = int(np.floor(yy / ly)) - 1
            v = (yy / ly) - np.floor(yy / ly)
            beta_v = beta(v)

            dx = 0.0
            dy = 0.0
            for l in range(4):
                for k in range(4):
                    weight = beta_u[l] * beta_v[k]
                    # 最上一行 (row = 0) 的 y = height 正好落在定义域上边界, 它的
                    # 第 4 个三次基权重恒为 0: 索引夹一下不改变任何数值, 也不必为此
                    # 把外圈加深 (notation_guide.md 1.4).
                    kk = min(RING + iy + k, n_cells_y + 2)
                    dx += weight * lattice[kk, RING + ix + l, 0]
                    dy += weight * lattice[kk, RING + ix + l, 1]

            coords[row, col, 0] += dx
            coords[row, col, 1] += dy

    return interpolate(image, coords, method=interpolation_method)


if __name__ == "__main__":
    # Image loading and preprocessing
    image_path = 'grid.png'
    image_name = 'grid'
    image = Image.open(image_path).convert('L')  # Convert to grayscale
    image = np.array(image)

    # 每维的单元数; 控制网格是 (n_cells + 3) x (n_cells + 3)
    n_cells_x = 20
    n_cells_y = 20
    lattice = np.zeros((n_cells_y + 3, n_cells_x + 3, 2))

    def set_control(ix, iy, dx, dy):
        """设置锚点 (ix, iy) 处的控制点位移, 槽位顺序固定为 (dx, dy)."""
        lattice[RING + iy, RING + ix] = [dx, dy]

    # 一圈控制点位移 (键是 (ix, iy), 值是 (dx, dy))
    set_control(7, 7, 15, 15)
    set_control(7, 10, -15, 0)
    set_control(10, 7, 0, -15)
    set_control(7, 13, 15, -15)
    set_control(13, 7, -15, 15)
    set_control(13, 10, 15, 0)
    set_control(10, 13, 0, 15)
    set_control(13, 13, -15, -15)

    transformed_image = inversely_transform_image_ffd(
        image, n_cells_x, n_cells_y, lattice, interpolation_method="bilinear"
    )

    # Plot the original and processed images side by side for comparison
    plt.figure(figsize=(12, 6))

    # Plot the original image
    plt.subplot(1, 2, 1)
    plt.imshow(image, cmap='gray')
    plt.title("Original Image") 
    plt.axis('off')  # Hide axis ticks

    # Plot the transformed image
    plt.subplot(1, 2, 2)
    plt.imshow(transformed_image, cmap='gray')
    plt.title("Transformed Image")
    plt.axis('off')  # Hide axis ticks

    # Display the comparison
    plt.tight_layout()
    save_path = f"Comparision-{image_name}.png"
    plt.savefig(save_path)
    plt.show()
