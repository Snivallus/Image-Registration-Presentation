"""Bilinear / bicubic resampling in this project's coordinate convention.

Convention (`materials/notation_guide.md` 1.5):
  * the frame is x = column index direction (rightwards), y = H - row (upwards):
    pixel (row, col) sits at (x, y) = (col, H - row), so the image occupies the
    first quadrant and a positive angle is counterclockwise in the plot;
  * the image is `image[row, col]`, read from disk as it is -- never flipped;
  * a coordinate array is `coords[row, col, ch]` with `ch = 0` -> x and
    `ch = 1` -> y (up-positive, so a downward motion is negative), the same
    channel order as a displacement field;
  * the (x, y) -> [row, col] conversion therefore happens here, and nowhere else:
    every caller passes (x, y) channels; this function maps y back to the row
    coordinate H - y and blends the two rows bracketing it (larger y = smaller row).

`deck/ppt/code/ffd_registration.py::warp` is the vectorised twin of the bilinear
branch; the two must agree to rounding (measured: $7.3\times10^{-12}$).
"""

import numpy as np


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
    """
    original_height, original_width = image.shape

    # Coordinates: channel 0 is x (the column axis), channel 1 is y (upwards).
    # 把 y 换回行坐标 H - y 之后, 下面的采样与"行向下"的版本逐字相同.
    x, y = indices[..., 0].ravel(), indices[..., 1].ravel()
    y = original_height - y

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


if __name__ == "__main__":
    # A 3x3 image; sample it on a 5x5 grid. Pixels sit at (x, y) = (col, 3 - row),
    # so x runs over [0, 2] and y over [1, 3] -- the three rows of the image.
    image = np.array([
        [100, 150, 200],
        [50, 100, 150],
        [0, 50, 100]
    ])

    x, y = np.meshgrid(np.linspace(0, 2, 5), np.linspace(1, 3, 5), indexing="xy")
    indices = np.stack((x, y), axis=-1)  # channels are (x, y)

    interpolated_image = interpolate(image, indices, method="bilinear")
    print("Interpolated Image:")
    print(interpolated_image)

    # Sampling each pixel at its own position (x, y) = (col, H - row) must return
    # the image itself. Note H, not H-1: the position of a pixel is the top-left
    # corner of its cell, so the bottom row sits at y = 1 and y = 0 is the image's
    # lower edge (notation_guide.md 1.5).
    rows, cols = np.meshgrid(np.arange(3), np.arange(3), indexing="ij")
    coords = np.stack((cols, 3 - rows), axis=-1)
    identity = interpolate(image, coords, method="bilinear")
    assert np.array_equal(identity, image), "pixel positions must reproduce the image"
    print("pixel positions (x, y) = (col, H - row) reproduce the image exactly")
