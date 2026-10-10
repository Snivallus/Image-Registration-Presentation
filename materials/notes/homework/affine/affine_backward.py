import numpy as np
from PIL import Image
import matplotlib.pyplot as plt

def apply_affine_transformation(transformation_types, params=None):
    """
    Apply a series of affine transformations (scaling, rotation, translation, shear_vertical, shear_horizontal)
    by multiplying their corresponding transformation matrices together.

    Parameters:
    - transformation_types: A list of transformation types (e.g., ['scaling', 'rotation', 'translation']).
    - params: A list of parameter dictionaries, each corresponding to a transformation in `transformation_types`.
        Example: 
        [
            {'cx': 2, 'cy': 2},       # for scaling
            {'theta': 45},            # for rotation
            {'tx': 10, 'ty': 20},     # for translation
            {'sv': 0.5},              # for shear_vertical
            {'sh': 0.5}               # for shear_horizontal
        ]

    Returns:
    - A: The combined affine transformation matrix as a result of all the transformations.
    """

    # Initialize the result matrix as the identity matrix
    A_total = np.eye(3)

    # Process each transformation type and apply the corresponding transformation matrix
    for transformation_type, param in zip(transformation_types, params):
        if transformation_type == 'scaling':
            cx = param.get('cx', 1)
            cy = param.get('cy', 1)
            A = np.array([
                [cx, 0, 0],
                [0, cy, 0],
                [0, 0, 1]
            ])
        elif transformation_type == 'rotation':
            theta = np.radians(param.get('theta', 0))  # Convert to radians
            A = np.array([
                [np.cos(theta), -np.sin(theta), 0],
                [np.sin(theta), np.cos(theta), 0],
                [0, 0, 1]
            ])
        elif transformation_type == 'translation':
            tx = param.get('tx', 0)
            ty = param.get('ty', 0)
            A = np.array([
                [1, 0, tx],
                [0, 1, ty],
                [0, 0, 1]
            ])
        elif transformation_type == 'shear_vertical':
            sv = param.get('sv', 0)
            A = np.array([
                [1, sv, 0],
                [0, 1, 0],
                [0, 0, 1]
            ])
        elif transformation_type == 'shear_horizontal':
            sh = param.get('sh', 0)
            A = np.array([
                [1, 0, 0],
                [sh, 1, 0],
                [0, 0, 1]
            ])
        else:
            raise ValueError(f"Unknown transformation type: {transformation_type}")

        # Apply the transformation matrix by multiplying with the cumulative result matrix
        A_total = np.dot(A_total, A)

    return A_total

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

    # 坐标通道 0 是 x (列), 通道 1 是 y (向上); 把 y 换回行坐标 H - y 之后再采样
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

def inversely_transform_image(image, A, output_shape=None, interpolation_method="bilinear"):
    """
    Inversely transform an image using a specified affine transformation

    方向约定: BACKWARD 映射 (gather) — 对输出图的每个格点求它在输入图中的采样位置,
    所以走的是 A 的逆. 见 notation_guide.md 1.3.

    空间帧见 notation_guide.md 1.5: x = 列索引方向 (向右), y = H - row (向上),
    原点在图像左下角. A 作用在教科书的 (x, y) 上, 因此 theta > 0 在图上呈逆时针.

    Parameters:
        image (np.ndarray): Input image as a 2D array.
        A: Affine transformation, acting on homogeneous (x, y, 1).
        output_shape (tuple): Shape of the output image (height, width). If None, use the input image's shape.
        interpolation_method (str): Interpolation method for pixel values ('nearest', 'bilinear', 'bicubic').

    Returns:
        np.ndarray: Transformed image with the specified output shape.
    """
    if output_shape is None:
        output_shape = image.shape
        print(output_shape)

    # Compute the inverse of the transformation matrix
    A_inv = np.linalg.inv(A)

    # Generate the coordinate grid for the target image.
    # 通道顺序是 (x, y): 见 notation_guide.md 1.5. 这样 A 才真的作用在 (x, y) 上 —
    # 若按 [row, col] 顺序堆叠, 矩阵会被隐式作用在 (y, x) 上, tx 会去平移行.
    height, width = output_shape
    row, col = np.meshgrid(np.arange(height), np.arange(width), indexing="ij")
    x = col.ravel().astype(np.float64)
    y = (height - row).ravel().astype(np.float64)
    target_coords = np.stack((x, y, np.ones_like(x)), axis=-1)

    # Apply the inverse transformation to map target coordinates back to source coordinates
    source_coords = target_coords @ A_inv.T
    source_coords = source_coords[..., :2] # Normalize homogeneous coordinates

    # Reshape the source coordinates to match the target shape
    source_indices = source_coords.reshape((height, width, 2))

    # Interpolate pixel values from the source image
    transformed_image = interpolate(image, source_indices, method=interpolation_method)

    return transformed_image

if __name__ == "__main__":
    image_path = 'DIP Fig 02.36(a)(letter_T).tif'
    image_name = 'DIP Fig 02.36(a)(letter_T)'
    image = Image.open(image_path).convert('L')  # Convert the image to grayscale ('L' mode)
    image = np.array(image)  # Convert the grayscale image to a numpy array  

    # Affine transformation type ('scaling', 'rotation', 'translation', 'shear_vertical', 'shear_horizontal')
    # Example: 
        # [
        #     {'cx': 2, 'cy': 2},       # for scaling
        #     {'theta': 45},            # for rotation
        #     {'tx': 10, 'ty': 20},     # for translation
        #     {'sv': 0.5},              # for shear_vertical
        #     {'sh': 0.5}               # for shear_horizontal
        # ]
    height, width = image.shape
    option = 2
    if option == 1:
        # 常数按新空间帧给: 原点搬到图像中心, 中心在 x = 0.5*width, y = 0.5*height;
        # theta < 0 即图上顺时针 (notation_guide.md 1.5)
        transformation_types = ['translation', 'rotation', 'translation']
        params = [{'tx': 0.5 * width, 'ty': 0.5 * height},
                  {'theta': -21},
                  {'tx': -0.5 * width, 'ty': -0.5 * height}]
    else:
        # 横向 (x) 放大 1.3 倍, 纵向 (y) 缩小 0.7 倍
        transformation_types = ['translation', 'scaling', 'translation']
        params = [{'tx': 0.5 * width, 'ty': 0.5 * height},
                  {'cx': 1.3, 'cy': 0.7},
                  {'tx': -0.5 * width, 'ty': -0.5 * height}]

    interpolation_method="bicubic"

    # Get the combined affine transformation matrix
    A = apply_affine_transformation(transformation_types, params)
    print(A)

    # Output shape is the same as the input image
    output_shape = np.array(image.shape)

    # Apply the inverse transformation to the image
    transformed_image = inversely_transform_image(
        image, A=A, output_shape=output_shape, interpolation_method=interpolation_method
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