# Injectivity Conditions of 2D and 3D Uniform Cubic B-Spline Functions

Yongchoel Choi and Seungyong Lee<sup>1</sup> 

Department of Computer Science and Engineering, Pohang University of Science and Technology (POSTECH), Pohang, 790-784, Korea 

Received December 31, 1999; revised July 15, 2000; accepted August 1, 2000; published online October 13, 2000 

Uniform cubic B-spline functions have been used for mapping functions in various areas such as image warping and morphing, 3D deformation, and volume morphing. The injectivity (one-to-one property) of a mapping function is crucial to obtaining desirable results in these areas. This paper considers the injectivity conditions of 2D and 3D uniform cubic B-spline functions. We propose a geometric interpretation of the injectivity of a uniform cubic B-spline function, with which 2D and 3D cases can be handled in a similar way. Based on our geometric interpretation, we present sufficient conditions for injectivity which are represented in terms of control point displacements. These sufficient conditions can be easily tested and will be useful in guaranteeing the injectivity of mapping functions in application areas. °c 2000 Academic Press 

## 1. INTRODUCTION

In computer graphics, mapping functions that transform certain domains into themselves are widely used. In image warping and morphing, an image is distorted by a 2D mapping function that provides a new position for each point in the image [14]. In deformation techniques such as free-form deformations [12], 3D mapping functions are used to determine the deformed positions of object points. In volume morphing, user-specified features are aligned by distorting given volumes with 3D mapping functions [2, 10]. 

In these areas, the injectivity (one-to-one property) of a mapping function is essential to obtaining good results. In image warping and morphing, if a mapping function is not injective, the resulting distorted image may contain undesirable wrinkles because parts of the original image are folded upon nearby parts. Several techniques have been developed to generate injective mapping functions for image warping and morphing [3, 7–9]. 

In deformation techniques, the injectivity of a mapping function guarantees that no selfintersection is introduced to an object in the deformation process. In volume morphing, there is no ambiguity in determining the voxel values of a distorted volume provided that the mapping function is injective. 

Due to their local control property and simplicity, uniform cubic B-spline functions have been used for mapping functions in image morphing and 3D deformation. A 2D uniform cubic B-spline function is defined by applying uniform cubic B-spline bases to 2D control points in a 2D control lattice. Similarly, a 3D uniform cubic B-spline function is determined by a 3D parallelepiped control lattice that consists of 3D control points. Note that each of the 2D and 3D B-spline functions is different from a B-spline surface, which is a function from 2D to 3D and is obtained from a 2D control lattice with 3D control points. Lee et al. used 2D B-spline functions to efficiently generate mapping functions in image morphing [8, 9]. Three-dimensional B-spline functions have been adopted to develop direct manipulation techniques for free-form deformations [5, 6]. 

Figure 1 gives an example of the application of 2D B-spline functions to image warping. Figure 1a is the original image with a control lattice overlaid on it. In Fig. 1b, the control lattice is changed to obtain a warped image. Figure 1c shows that a noninjective B-spline function generates an undesirable foldover, where the nose is covered with the mouth. In Fig. 2, 3D B-spline functions are used to deform a 3D object. Figure 2a shows a shark with a control lattice overlaid around the tail. The tail can be deformed by manipulating the control lattice, as shown in Fig. 2b. In Fig. 2c, the 3D B-spline function resulting from the changed control lattice is not injective and the back part of the tail penetrates the front part in the deformed shape. 

To obtain injective mapping functions in image morphing, Lee et al. presented a sufficient condition for the injectivity of a 2D uniform cubic B-spline function [8, 9]. The sufficient condition provides a single bound for the displacements of control points that guarantees the injectivity of a 2D B-spline function. However, the condition cannot cover the cases in which several control point displacements are above the bound and other are far below the bound while the resulting function is still injective. Goodman and Unsworth proposed a sufficient condition for a 2D B´ezier surface to be injective [4], which can be applied to a 2D B-spline function. For an m × n lattice of control points, the condition contains $2 m ( m + 1 ) + 2 n ( n + 1 )$ linear inequalities. Unfortunately, when the number of control points is large, the time to check the condition becomes prohibitive. Although it could be useful in 3D deformation and volume morphing, there has been no research on an injectivity condition for a 3D B-spline function. 

In this paper, we consider the injectivity conditions of 2D and 3D uniform cubic B-spline functions. We first propose a geometric interpretation of the injectivity of a 2D B-spline function. Based on this geometric interpretation, we obtain novel sufficient conditions for the injectivity of a 2D B-spline function. The sufficient conditions are represented by inequalities of control point displacements and cover more cases than the previous result [8, 9]. To examine the injectivity condition of a 3D B-spline function, which has not been explored yet, we expand the geometric interpretation of injectivity to 3D. Sufficient conditions for the injectivity of a 3D B-spline function are then obtained, which are also represented by inequalities of control point displacements. 

The remainder of this paper is organized as follows. In Section 2, we review the mathematical preliminaries. Sections 3 and 4 consider the injectivity conditions of 2D and 3D B-spline functions, respectively. Section 5 concludes this paper with future work descriptions. 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/fca75f7ce8f2a8ed2750f361950788df82fa9359ff87ad6fc28bf5aec281738d.jpg)



FIG. 1. 2D B-spline functions for image warping.


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/f87410b10169e2a9367e7f018bbc573ca753c73af248fbd25b445f46db7242de.jpg)



FIG. 2. 3D B-spline functions for deformation.


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/9a1f1e20b26fb7ba7c9b311d7a0e5af2934b93fa0e621e89c688c30174472661.jpg)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/8d8c85d857941f55a9cafa33254686b7de7f1f8a45b9a3c1bb93d74de5f9a12b.jpg)



FIG. 9. Region BPH(O, 1) from different viewpoints.


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/b975d281df40aa12c764d85407acf49e9d3a976e9cb026484461d08f01bf8c9a.jpg)


## 2. MATHEMATICAL PRELIMINARIES

Let $F _ { 2 }$ be a 2D uniform cubic B-spline function defined with an $( m + 3 ) \times ( n + 3 )$ control lattice 8. Function $F _ { 2 }$ consists of $m \times n \ 2 \mathrm { D }$ patches, each of which is determined by $4 \times 4$ control points in $R ^ { 2 }$ . The injectivity of function $F _ { 2 }$ may be violated in two cases. First, a global violation of the injectivity happens when a patch of $F _ { 2 }$ intersects another patch. Due to the convex hull property of B-splines, this global violation is possible only if the control lattice 8 contains a self-intersection. Second, the injectivity may be violated locally in a patch even though the control lattice 8 is not self-intersecting. Although it is counterintuitive that a B-spline function may not be injective when a control lattice does not self-intersect, Lee et al. showed an example of such a configuration [9]. 

In applications of B-spline functions such as morphing and deformation, the global violation of injectivity is not allowed in most cases and can be prevented by using control lattices which are free from self-intersection. Hence, in this paper, we focus on the local injectivity of a B-spline function, which cannot be determined by checking the self-intersection of a control lattice. 

When we investigate sufficient conditions for the local injectivity of function $F _ { 2 }$ , it is sufficient to consider only one patch of $F _ { 2 }$ because the same conditions can be applied to all other patches. Without loss of generality, we represent a 2D uniform cubic B-spline function by a patch $f _ { 2 }$ , which is defined by 

$$
f _ {2} (u, v) = (x, y) = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} B _ {i} (u) B _ {j} (v) \phi_ {i j},\tag{1}
$$

where $0 \leq u , v \leq 1$ . Uniform cubic B-spline basis functions, $B _ { 0 } , B _ { 1 } , B _ { 2 }$ , and $B _ { 3 }$ , are defined by 

$$
\begin{array}{l} B _ {0} (u) = \frac {(1 - u) ^ {3}}{6}, \\ B _ {1} (u) = \frac {3 u ^ {3} - 6 u ^ {2} + 4}{6}, \\ B _ {2} (u) = \frac {- 3 u ^ {3} + 3 u ^ {2} + 3 u + 1}{6}, \\ B _ {3} (u) = \frac {u ^ {3}}{6}, \end{array}
$$

where $0 \le u \le 1 . \phi _ { i j } = ( x _ { i j } , y _ { i j } ) , i , j = 0 , 1 , 2 , 3$ , are $4 \times 4$ control points that determine function $f _ { 2 }$ . Similarly, we represent a 3D uniform cubic B-spline function by a patch $f _ { 3 }$ , which is defined by 

$$
f _ {3} (u, v, w) = (x, y, z) = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \sum_ {k = 0} ^ {3} B _ {i} (u) B _ {j} (v) B _ {k} (w) \phi_ {i j k},\tag{2}
$$

where $0 \leq u , v , w \leq 1$ 

Functions $f _ { 2 }$ and $f _ { 3 }$ are locally injective if and only if their Jacobian matrices are nonsingular all over the domain [1]. The Jacobian matrix of $f _ { 2 }$ is defined by 

$$
J (f _ {2}) = \left[ \begin{array}{c c} \frac {\partial x}{\partial u} & \frac {\partial x}{\partial v} \\ \frac {\partial y}{\partial u} & \frac {\partial y}{\partial v} \end{array} \right].
$$

The Jacobian matrix of function $f _ { 3 }$ is defined by 

$$
J (f _ {3}) = \left[ \begin{array}{c c c} \frac {\partial x}{\partial u} & \frac {\partial x}{\partial v} & \frac {\partial x}{\partial w} \\ \frac {\partial y}{\partial u} & \frac {\partial y}{\partial v} & \frac {\partial y}{\partial w} \\ \frac {\partial z}{\partial u} & \frac {\partial z}{\partial v} & \frac {\partial z}{\partial w} \end{array} \right].
$$

It is known that a square matrix is nonsingular if and only if its row vectors are linearly independent [13]. Hence, function $f _ { 2 }$ is locally injective if and only if two 2D vectors, $\begin{array} { r } { ( \frac { \partial x } { \partial u } , \frac { \partial x } { \partial v } ) } \end{array}$ and $\begin{array} { r } { ( \frac { \partial y } { \partial u } , \frac { \partial y } { \partial v } ) } \end{array}$ , are linearly independent all over the domain. Similarly, function $f _ { 3 }$ is locally injective if and only if three 3D vectors, $\begin{array} { r } { ( \frac { \partial x } { \partial u } , \ \frac { \partial x } { \partial v } , \ \frac { \partial x } { \partial w } ) , \ ( \frac { \partial y } { \partial u } , \ \frac { \partial y } { \partial v } , \ \frac { \partial y } { \partial w } ) } \end{array}$ , and $\textstyle { \big ( } { \frac { \partial z } { \partial u } }$ $\begin{array} { r } { \frac { \partial z } { \partial v } , \frac { \partial z } { \partial w } ) } \end{array}$ , are linearly independent. In Sections 3 and 4, these conditions are interpreted geometrically to obtain sufficient conditions for the local injectivity of functions $f _ { 2 }$ and $f _ { 3 }$ , respectively. 

The following properties of uniform cubic B-spline basis functions and their derivatives are used in later sections. 

- $B_{i}(u) \geq 0$ , for $i = 0, 1, 2, 3$ - $\sum_{i=0}^{3} B_{i}(u) = 1$ - $B_{i}(u) = B_{3-i}(1-u)$ , for $i = 0, 1, 2, 3$ - $\sum_{i=0}^{3} |B_{i}'(u)| = -2u^{2} + 2u + 1 \leq \frac{3}{2}$ - $B_{i}'(u) = -B_{3-i}'(1-u)$ , for $i = 0, 1, 2, 3$ . 

## 3. INJECTIVITY CONDITIONS OF 2D B-SPLINE FUNCTIONS

In this section, we first propose a geometric interpretation of the local injectivity condition ofa 2D uniform cubic B-spline function $f _ { 2 }$ . The two row vectors in the Jacobian matrix $J ( f _ { 2 } )$ are mapped to two regions in $R ^ { 2 }$ such that $f _ { 2 }$ is locally injective if no line simultaneously passes through the origin and the two regions. We then obtain sufficient conditions for the local injectivity of $f _ { 2 }$ by computing control point displacements which guarantee such a configuration of the two regions. 

## 3.1. Geometric Interpretation of 2D Injectivity

Let $f _ { 2 }$ be a 2D uniform cubic B-spline function defined by Eq. (1). The injectivity of function $f _ { 2 }$ is determined by the configuration of the $4 \times 4$ control points $\phi _ { i j } , i , j =$ 0, 1, 2, 3. When $\phi _ { i j }$ equals $\phi _ { i j } ^ { 0 } = ( i - 1 , j - 1 )$ for all $i , j$ , function $f _ { 2 }$ is reduced to an identity function. Let $\Delta \phi _ { i j }$ be the displacement of control point $\phi _ { i j }$ from $\phi _ { i j } ^ { 0 }$ ; that is $\Delta \phi _ { i j } =$ $\phi _ { i j } - \phi _ { i j } ^ { 0 } = ( \Delta x _ { i j } , \Delta y _ { i j } )$ . Then function $f _ { 2 }$ can be represented by 

$$
f _ {2} (u, v) = (u, v) + \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} B _ {i} (u) B _ {j} (v) \Delta \phi_ {i j}.
$$

Now we have 

$$
\frac {\partial x}{\partial u} = 1 + \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} D _ {i j} ^ {u} (u, v) \Delta x _ {i j},
$$

$$
\frac {\partial x}{\partial v} = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} D _ {i j} ^ {v} (u, v) \Delta x _ {i j},
$$

$$
\frac {\partial y}{\partial u} = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} D _ {i j} ^ {u} (u, v) \Delta y _ {i j},
$$

$$
\frac {\partial y}{\partial v} = 1 + \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} D _ {i j} ^ {v} (u, v) \Delta y _ {i j},
$$

where $D _ { i j } ^ { u } ( u , v ) = B _ { i } ^ { \prime } ( u ) B _ { j } ( v )$ and $D _ { i j } ^ { v } ( u , v ) = B _ { i } ( u ) B _ { j } ^ { \prime } ( v )$ 

Let $\Omega _ { 2 }$ be a rectangular domain in ${ \dot { R } } ^ { 2 }$ that contains points $( u , v )$ such that $0 \leq u , v \leq 1$ Let $\begin{array} { r } { \mathbf { r } _ { 1 } = ( \frac { \partial x } { \partial u } , \frac { \partial x } { \partial v } ) } \end{array}$ and $\begin{array} { r } { \mathbf { r } _ { 2 } = ( \frac { \partial y } { \partial u } , \frac { \partial y } { \partial v } ) } \end{array}$ denote the row vectors of the Jacobian matrix $J ( f _ { 2 } )$ Note that $\mathbf { r } _ { 1 }$ and $\mathbf { r } _ { 2 }$ are functions from $\Omega _ { 2 }$ to $R ^ { 2 }$ that depend on u and v. Function $f _ { 2 }$ is locally injective all over the domain $\Omega _ { 2 }$ if and only if vectors $\mathbf { r } _ { 1 }$ and $\mathbf { r } _ { 2 }$ are linearly independent for each (u, v) in $\Omega _ { 2 }$ 

A 2D vector $( x , y )$ can be interpreted as a point $( x , y )$ in $R ^ { 2 }$ . In this paper, we use a 2D vector and a point in $R ^ { 2 }$ interchangeably. Two different 2D vectors $( x _ { 1 } , y _ { 1 } )$ and $( x _ { 2 } , y _ { 2 } )$ are linearly independent if and only if the line passing through the two points $( x _ { 1 } , y _ { 1 } )$ and $( x _ { 2 } , y _ { 2 } )$ does not intersect the origin. Hence, function $f _ { 2 }$ is locally injective over $\Omega _ { 2 }$ if and only if no line simultaneously passes through the origin, $\mathbf { r } _ { 1 }$ , and $\mathbf { r } _ { 2 }$ for any (u, v) in $\Omega _ { 2 }$ 

Let $S _ { 2 } ( \mathbf { c } , \delta )$ be a region in $R ^ { 2 }$ defined by 

$$
S _ {2} (\mathbf {c}, \delta) = \left\{(x + c _ {x}, y + c _ {y}) \mid x = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} D _ {i j} ^ {u} (u, v) \delta_ {i j}, y = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} D _ {i j} ^ {v} (u, v) \delta_ {i j} \right\},
$$

where $\mathbf { c } = ( c _ { x } , c _ { y } ) , | \delta _ { i j } | \leq \delta$ , and $0 \leq u , v \leq 1$ . Let ${ \bf e } _ { 1 } = ( 1 , 0 )$ and ${ \bf e } _ { 2 } = ( 0 , 1 )$ . Then, $S _ { 2 } ( \mathbf { e } _ { 1 } , \delta _ { x } )$ is the set of all possible values of $\mathbf { r } _ { 1 }$ from the configurations of control points $\phi _ { i j }$ that satisfy $| \Delta x _ { i j } | \le \delta _ { x }$ . Similarly, $S _ { 2 } ( \mathbf { e } _ { 2 } , \delta _ { y } )$ contains all possible values of $\mathbf { r } _ { 2 }$ under the constraint $| \Delta y _ { i j } | \le \delta _ { y }$ . Figure 3 shows a schematic diagram of $S _ { 2 } ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $S _ { 2 } ( \mathbf { e } _ { 2 } , \delta _ { y } )$ 

Let $\delta _ { x } = \operatorname* { m a x } \{ | \Delta x _ { i j } | \}$ and $\delta _ { y } = \operatorname* { m a x } \{ | \Delta y _ { i j } | \}$ . Then, for any $( u , v )$ in $\Omega _ { 2 } , \mathbf { r } _ { 1 }$ and $\mathbf { r } _ { 2 }$ are contained in $S _ { 2 } ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $S _ { 2 } ( \mathbf { e } _ { 2 } , \delta _ { \mathfrak { v } } )$ , respectively. Suppose that no line simultaneously intersects the origin, $S _ { 2 } ( \mathbf { e } _ { 1 } , \delta _ { x } )$ , and $S _ { 2 } ( \mathbf { e } _ { 2 } , \delta _ { \mathfrak { v } } )$ as shown in Fig. 3. In this case, for each $( u , v )$ in $\Omega _ { 2 }$ , no line can simultaneously passes through the origin, $\mathbf { r } _ { 1 }$ , and $\mathbf { r } _ { 2 }$ and hence function $f _ { 2 }$ is locally injective. The following lemma summarizes the relationship of $S _ { 2 } ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $S _ { 2 } ( \mathbf { e } _ { 2 } , \delta _ { y } )$ with the local injectivity of function $f _ { 2 }$ 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/bbb01ce1941e46c47526e16cbcce3bacfc72afaf560aa200546c53b4e9ded952.jpg)



FIG. 3. A schematic diagram of $S _ { 2 } ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $S _ { 2 } ( \mathbf { e } _ { 2 } , \delta _ { y } )$


LEMMA 1. Function $f _ { 2 }$ is locally injective all over the domain ifno line simultaneously passes through the origin, $S _ { 2 } ( \mathbf { e } _ { 1 } , \delta _ { x } )$ , and $S _ { 2 } ( \mathbf { e } _ { 2 } , \delta _ { y } )$ . 

To determine the values of $\delta _ { x }$ and $\delta _ { y }$ that satisfy the condition in Lemma 1, it is necessary to represent the shape of $S _ { 2 } ( \mathbf { c } , \delta )$ in terms of c and δ. Since it is not easy to analyze the exact shape of $S _ { 2 } ( \mathbf { c } , \delta )$ , we find two simple regions in $R ^ { 2 }$ that include $S _ { 2 } ( \mathbf { c } , \delta )$ . The shape of $S _ { 2 } ( \mathbf { c } , \delta )$ can then be approximated by the intersection of the two regions. 

## 3.2. Bounding Regions of $S _ { 2 } ( \mathbf { c } , \delta )$

Let BS(c, δ) be a rectangular region in $R ^ { 2 }$ defined by 

$$
B S (\mathbf {c}, \delta) = \left\{(x + c _ {x}, y + c _ {y}) | | x | \leq \frac {3}{2} \delta , | y | \leq \frac {3}{2} \delta \right\},
$$

where ${ \bf c } = ( c _ { x } , c _ { y } )$ . Let O denote the origin in $R ^ { 2 }$ . Figure 4a shows the configuration of $B S ( \mathbf { 0 } , \delta )$ . It is simple to verify that $B S ( \mathbf { c } , \delta )$ is a bounding region of $S _ { 2 } ( \mathbf { c } , \delta )$ by using the properties of uniform cubic B-spline basis functions. In the proofs of the following lemmas about bounding regions, without loss of generality, we only consider the case when c is the origin O. 

LEMMA 2. $S _ { 2 } ( \mathbf { c } , \delta ) \subset B S ( \mathbf { c } , \delta )$ 

Proof. For each point $( x , y ) \in S _ { 2 } ( \mathbf { O } , \delta )$ , we have 

$$
\begin{array}{l} | x | = \left| \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} D _ {i j} ^ {u} (u, v) \delta_ {i j} \right| \\ \leq \sum_ {i = 0} ^ {3} | B _ {i} ^ {\prime} (u) | \sum_ {j = 0} ^ {3} B _ {j} (v) \delta \\ \leq \frac {3}{2} \delta . \end{array}
$$

Similarly, we can show that $| y | \leq \frac 3 2 \delta$ 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/dc8fac96850a4b2eb06eea2ab76352d9c9187120275b5d4ddee356a72f5435b1.jpg)



(a) BS(O, δ)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/ce49aa7089fb4ea4cb253f2aecaf28adcc9c61f266e266eda007af341fc94640.jpg)



(b) BD(O, δ)



FIG. 4. Regions (a) BS(O, δ) and (b) BD(O, δ).


To obtain the second bounding region of $S _ { 2 } ( \mathbf { c } , \delta )$ , we introduce a constant $K _ { 2 }$ that is related to uniform cubic B-spline basis functions, 

$$
K _ {2} = \max _ {0 \leq u, v \leq 1} \{g _ {2} (u, v) \},
$$

where 

$$
g _ {2} (u, v) = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \left| D _ {i j} ^ {u} (u, v) + D _ {i j} ^ {v} (u, v) \right|.
$$

To compute the value of $K _ { 2 }$ , the domain $\Omega _ { 2 } = \{ ( u , v ) \mid 0 \leq u , v \leq 1 \}$ is partitioned to a very dense grid with the grid spacing $1 0 ^ { - 1 0 }$ . We then evaluate the function $g _ { 2 }$ at every grid point, and the maximum occurs at $( u _ { 0 } , u _ { 0 } )$ , where $u _ { 0 } = 0 . 2 4 4 8 2 1 0 0 7 8$ or $u _ { 0 } = 0 . 7 5 5 1 7 8 9 9 2 2$ Thus, $K _ { 2 }$ is approximately 2.046392675. 

Let $B D ( \mathbf { c } , \delta )$ be a region in $R ^ { 2 }$ defined by 

$$
B D (\mathbf {c}, \delta) = \left\{\left(x + c _ {x}, y + c _ {y}\right) \mid | x + y | \leq K _ {2} \delta , | x - y | \leq K _ {2} \delta \right\}.
$$

Figure 4b shows the configuration of BD(O, δ). The following lemma shows that $B D ( \mathbf { c } , \delta )$ is a bounding region of $S _ { 2 } ( \mathbf { c } , \delta )$ . 

LEMMA 3. $S _ { 2 } ( \mathbf { c } , \delta ) \subset B D ( \mathbf { c } , \delta ) .$ 

Proof. Let $R _ { z } ( S _ { 2 } ( { \bf O } , \delta ) )$ be the region in $R ^ { 2 }$ that corresponds to the rotation of $S _ { 2 } ( \mathbf { O } , \delta )$ by $- { \frac { \pi } { 4 } }$ with respect to the origin, 

$$
R _ {z} (S _ {2} (\mathbf {O}, \delta)) = \left\{(x ^ {\prime}, y ^ {\prime}) \mid x ^ {\prime} = \frac {1}{\sqrt {2}} (x + y), y ^ {\prime} = \frac {1}{\sqrt {2}} (- x + y) \right\},
$$

where $( x , y ) \in S _ { 2 } ( \mathbf { O } , \delta )$ . Let $R _ { z } ( B D ( { \bf O } , \delta ) )$ be the rotation of BD(O, δ) by $- { \frac { \pi } { 4 } }$ with respect to the origin, 

$$
R _ {z} (B D (\mathbf {O}, \delta)) = \left\{(x ^ {\prime}, y ^ {\prime}) \mid | x ^ {\prime} | \leq \frac {K _ {2}}{\sqrt {2}} \delta , | y ^ {\prime} | \leq \frac {K _ {2}}{\sqrt {2}} \delta \right\}.
$$

For each point $( x ^ { \prime } , y ^ { \prime } ) \in R _ { z } ( S _ { 2 } ( \mathbf { O } , \delta ) )$ , we have 

$$
\begin{array}{l} | x ^ {\prime} | = \left| \frac {1}{\sqrt {2}} \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \big (D _ {i j} ^ {u} (u, v) + D _ {i j} ^ {v} (u, v) \big) \delta_ {i j} \right| \\ \leq \frac {1}{\sqrt {2}} \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \big | D _ {i j} ^ {u} (u, v) + D _ {i j} ^ {v} (u, v) \big | | \delta_ {i j} | \\ \leq \frac {K _ {2}}{\sqrt {2}} \delta . \end{array}
$$

Similarly, we can show that $\begin{array} { r } { | y ^ { \prime } | \leq \frac { K _ { 2 } } { \sqrt { 2 } } \delta } \end{array}$ by using 

$$
K _ {2} = \max _ {0 \leq u, v \leq 1} \left\{\sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \left| D _ {i j} ^ {u} (u, v) - D _ {i j} ^ {v} (u, v) \right| \right\},
$$

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/50b4bf45d595d672a82eb5d26de4cbe29c96af720f11c1290d3898f32463db99.jpg)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/9c8c67ffe25961d18c0633663c5e3031889dcb95cc734ac70d20d72da122f71c.jpg)



(a) $\mathcal { B } \mathcal { P } ( \mathbf { O } , \delta )$



(b) $B C ( \mathbf { O } , \delta )$ overlaid on BP(O, δ)



FIG. 5. Regions (a) BP(O, δ) and (b) BC(O, δ).


which holds from $B _ { j } ( v ) = B _ { 3 - j } ( 1 - v )$ and $B _ { i } ^ { \prime } ( v ) = - B _ { 3 - i } ^ { \prime } ( 1 - v )$ . Then we have $R _ { z } ( S _ { 2 } ( \mathbf { O } , \delta ) ) \subset R _ { z } ( B D ( \mathbf { O } , \delta ) )$ , which implies $S _ { 2 } ( \mathbf { O } , \delta ) \subset B D ( \mathbf { O } , \delta )$ 

Let $B P ( \mathbf { c } , \delta )$ be the intersection of $B S ( \mathbf { c } , \delta )$ and $B D ( \mathbf { c } , \delta )$ 

$$
B P (\mathbf {c}, \delta) = B S (\mathbf {c}, \delta) \cap B D (\mathbf {c}, \delta).
$$

Figure 5a shows the configuration of $B P ( \mathbf { O } , \delta )$ . It trivially holds that $B P ( \mathbf { c } , \delta )$ is a polygonal bounding region of $S _ { 2 } ( \mathbf { c } , \delta )$ . 

LEMMA 4. $S _ { 2 } ( \mathbf { c } , \delta ) \subset B P ( \mathbf { c } , \delta )$ 

Let $B C ( \mathbf { c } , \delta )$ be a circular region in $R ^ { 2 }$ defined by 

$$
B C (\mathbf {c}, \delta) = \{(x + c _ {x}, y + c _ {y}) \mid x ^ {2} + y ^ {2} \leq (A _ {2} \delta) ^ {2} \},
$$

where $\mathbf { c } = ( c _ { x } , c _ { y } )$ and 

$$
A _ {2} = \sqrt {\left(\frac {3}{2}\right) ^ {2} + \left(K _ {2} - \frac {3}{2}\right) ^ {2}}.
$$

$B C ( \mathbf { c } , \delta )$ is the smallest circular region that encloses $B P ( \mathbf { c } , \delta )$ . Figure 5b shows the configuration of $B C ( \mathbf { O } , \delta )$ overlaid on $B P ( \mathbf { O } , \delta )$ . It is obvious that $B C ( \mathbf { c } , \delta )$ is a circular bounding region of $S _ { 2 } ( \mathbf { c } , \delta )$ 

LEMMA 5. $S _ { 2 } ( \mathbf { c } , \delta ) \subset B C ( \mathbf { c } , \delta )$ 

## 3.3. Sufficient Conditionsfor 2D Injectivity

With the geometric interpretation presented in Section 3.1 and the bounding regions obtained in Section 3.2, we can derive sufficient conditions for the local injectivity of a 2D uniform cubic B-spline function. Let $f _ { 2 }$ be the function defined by Eq. (1) and $\Delta \phi _ { i j } = \phi _ { i j } - \phi _ { i j } ^ { 0 } = ( \Delta x _ { i j } , \Delta y _ { i j } )$ for $i , j = 0 , 1 , 2 , 3$ . Let $\delta _ { x } = \operatorname* { m a x } \{ | \Delta x _ { i j } | \}$ and $\delta _ { y } =$ max $\{ | \Delta y _ { i j } | \}$ 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/296d982b54d12c4a3479156243011cbd5ca2a7d6a89a8aca97a96eab2de2c286.jpg)



FIG. 6. The configuration of $B P ( \mathbf { e } _ { 1 } , \frac { 1 } { K _ { 2 } } )$ and $B P ( \mathbf { e } _ { 2 } , \frac { 1 } { K _ { 2 } } )$


THEOREM 1. Function $f _ { 2 }$ is locally injective all over the domain $\begin{array} { r } { i f \delta _ { x } < \frac { 1 } { K _ { 2 } } } \end{array}$ and $\begin{array} { r } { \delta _ { y } < \frac { 1 } { K _ { 2 } } } \end{array}$ 

Proof. Suppose that $\begin{array} { r } { \delta _ { x } < \frac { 1 } { K _ { ? } } } \end{array}$ and $\begin{array} { r } { \delta _ { y } < \frac { 1 } { K _ { \gamma } } } \end{array}$ . Then we have $B P ( \mathbf { e } _ { 1 } , \delta _ { x } ) \subset \{ ( x , y ) \mid x +$ $y > 0 , x - y > 0 \}$ and $B P ( \mathbf { e } _ { 2 } , \delta _ { y } ) \subset \{ ( x , y ) \mid \overline { { x } } + y > 0 , x - y < 0 \}$ (see Fig. 6). Hence, no line that passes through the origin can intersect both $B P ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $B P ( \mathbf { e } _ { 2 } , \delta _ { y } )$ . From Lemma 4, this implies that no line simultaneously passes through the origin, $S _ { 2 } ( \mathbf { e } _ { 1 } , \delta _ { x } )$ , and $S _ { 2 } ( \mathbf { e } _ { 2 } , \delta _ { y } )$ . Then, from Lemma 1, function $f _ { 2 }$ is locally injective all over the domain. 

In Theorem 1, the sufficient condition for local injectivity provides the same bound for the x- and y-displacements of control points. This condition cannot cover cases in which function $f _ { 2 }$ may be locally injective if $\delta _ { y }$ is much smaller than $\frac { 1 } { K _ { 2 } }$ though $\begin{array} { r } { \delta _ { x } \ge \frac { 1 } { K _ { 2 } } } \end{array}$ . We can obtain a sufficient condition that can handle such a case by using the circular bounding region $B C ( \mathbf { c } , \delta )$ . We first show a lemma related to a line passing through the origin and regions $B C ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $B C ( \mathbf { e } _ { 2 } , \delta _ { y } )$ 

LEMMA 6. If there is a line that simultaneously passes through the origin, $B C ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $B C ( \mathbf { e } _ { 2 } , \delta _ { y } )$ , then $\begin{array} { r } { \delta _ { x } ^ { 2 } + \delta _ { y } ^ { 2 } \geq ( \frac { 1 } { A _ { 2 } } ) ^ { 2 } } \end{array}$ 

Proof. Let l be a line that passes through the origin, which is represented by $a x + b y =$ 0. Let $d _ { 1 }$ and $d _ { 2 }$ be the distances of $\mathbf { e } _ { 1 }$ and $\mathbf { e } _ { 2 }$ from line l, respectively. Then we have $d _ { 1 } = | a | / \sqrt { a ^ { 2 } + b ^ { 2 } }$ and $d _ { 2 } = | b | / \sqrt { a ^ { 2 } + b ^ { 2 } }$ , which gives $d _ { 1 } ^ { 2 } + d _ { 2 } ^ { 2 } = 1$ . Suppose that line l simultaneously intersects $B C ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $B C ( \mathbf { e } _ { 2 } , \delta _ { y } )$ . Figure 7 shows an example of such a configuration. Then we have $d _ { 1 } \leq A _ { 2 } \delta _ { x }$ and $d _ { 2 } \leq A _ { 2 } \delta _ { y }$ . This implies that $1 = d _ { 1 } ^ { 2 } + d _ { 2 } ^ { 2 } \leq$ $A _ { 2 } ^ { 2 } ( \delta _ { x } ^ { 2 } + \delta _ { y } ^ { 2 } )$ ). ■ 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/97782d4e8162b19c716c66ba9c608b7d8aaf5e01d32e6fc56589b2582bc36d29.jpg)



FIG. 7. A configuration of $B C ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $B C ( \mathbf { e } _ { 2 } , \delta _ { y } )$ with a line passing through the origin.


THEOREM 2. Function $f _ { 2 }$ is locally injective all over the domain $\begin{array} { r } { i f \delta _ { x } ^ { 2 } + \delta _ { y } ^ { 2 } < ( \frac { 1 } { A _ { 2 } } ) ^ { 2 } } \end{array}$ 

Proof. Suppose that $\begin{array} { r } { \delta _ { x } ^ { 2 } + \delta _ { y } ^ { 2 } < ( \frac { 1 } { A _ { 2 } } ) ^ { 2 } } \end{array}$ . Then, from Lemma $^ { 6 , }$ there cannot be a line passing through the origin that simultaneously intersects $B C ( \mathbf { e } _ { 1 } , \delta _ { x } )$ and $B C ( \mathbf { e } _ { 2 } , \delta _ { y } )$ . This implies from Lemmas 1 and 5 that function $f _ { 2 }$ is locally injective all over the domain. 

Since the constant $K _ { 2 }$ is approximately 2.046392675, the bounds $\frac { 1 } { K _ { 2 } }$ and $\textstyle { \bigl ( } { \frac { 1 } { A _ { 2 } } } { \bigr ) } ^ { 2 }$ given in Theorems 1 and 2 are approximately 0.488664767 and 0.392380757, respectively. Thus it seems that the sufficient conditions in Theorems 1 and 2 only provide very small bounds for control point displacements. However, by using the affine invariance property of B-splines, we can extend Theorems 1 and 2 to handle general cases with possibly large control point displacements. That is, we can apply the bounds to the normalized values of control point displacements instead of the given values. 

To normalize the control point displacements, we consider a 2D affine transformation $M _ { 2 }$ that moves the given control points $\phi _ { i j }$ toward the canonical positions $\phi _ { i j } ^ { 0 }$ . Let $\phi _ { i j } ^ { \prime }$ be the new position of a control point $\phi _ { i j }$ when it is transformed by $M _ { 2 }$ . We determine the affine transformation $M _ { 2 }$ so that it minimizes the approximation error, $\begin{array} { r } { \sum _ { i = 0 } ^ { 3 } \sum _ { j = 0 } ^ { 3 } \| \phi _ { i j } ^ { \prime } - \phi _ { i j } ^ { 0 } \| ^ { 2 } } \end{array}$ Such a transformation $M _ { 2 }$ can simply be obtained by using the matrix representation of $M _ { 2 }$ . For details of inferring an affine transformation from a set of corresponding point pairs and the least-squares solution of a linear system, refer to the references [11, 14]. Let $\Delta \phi _ { i j } ^ { \prime } = \phi _ { i j } ^ { \prime } - \phi _ { i j } ^ { 0 } = ( \Delta x _ { i j } ^ { \prime } , \Delta y _ { i j } ^ { \prime } )$ . Let $\delta _ { x } ^ { \prime } = \operatorname* { m a x } \{ | \Delta x _ { i j } ^ { \prime } | \}$ and $\delta _ { y } ^ { \prime } = \operatorname* { m a x } \{ | \Delta y _ { i j } ^ { \prime } | \}$ 

THEOREM 3. Function $f _ { 2 }$ is locally injective all over the domain ifthe 2D affine transformation $M _ { 2 }$ is invertible and $i f \delta _ { x } ^ { \prime }$ and $\delta _ { y } ^ { \prime }$ satisfy one ofthe conditions $\begin{array} { r } { \delta _ { x } ^ { \prime } < \frac { 1 } { K _ { 2 } } } \end{array}$ and $\begin{array} { r } { \delta _ { y } ^ { \prime } < \frac { 1 } { K _ { 2 } } } \end{array}$ $\begin{array} { r } { o r ( \delta _ { x } ^ { \prime } ) ^ { 2 } + ( \delta _ { y } ^ { \prime } ) ^ { 2 } < ( \frac { 1 } { A _ { 2 } } ) ^ { 2 } } \end{array}$ 

Proof. Let $f _ { 2 } ^ { \prime }$ be the 2D uniform cubic B-spline function determined by transformed control points $\begin{array} { r } { \phi _ { i j } ^ { \prime } . \mathrm { I f } \delta _ { x } ^ { \prime } < \frac { 1 } { K _ { 2 } } } \end{array}$ and $\begin{array} { r } { \delta _ { y } ^ { \prime } < \frac { 1 } { K _ { \gamma } } } \end{array}$ or if $\begin{array} { r } { ( \delta _ { x } ^ { \prime } ) ^ { 2 } + ( \delta _ { y } ^ { \prime } ) ^ { 2 } < ( \frac { 1 } { A _ { \ O } } ) ^ { 2 } } \end{array}$ , function $f _ { 2 } ^ { \prime }$ is locally injective all over the domain from Theorem 1 or Theorem 2, respectively. Due to the affine invariance property of B-splines, the function value $f _ { 2 } ( u , v )$ is mapped to the function value $f _ { 2 } ^ { \prime } ( u , v )$ by transformation $M _ { 2 }$ . If $M _ { 2 }$ is invertible, the mapping between $f _ { 2 } ( u , v )$ and $f _ { 2 } ^ { \prime } ( u , v )$ is a one-to-one correspondence. 

For example, when control point displacements $\Delta \phi _ { i j }$ are $( 5 , 5 )$ for all $i , j ,$ , it is obvious that function $f _ { 2 }$ is locally injective all over the domain. However, Theorems 1 and 2 do not cover this case because the conditions in them are not satisfied by $\Delta \phi _ { i j } = ( 5 , 5 )$ . In contrast, when we normalize the displacements $\Delta \phi _ { i j }$ , transformation $M _ { 2 }$ is a translation by $( - 5 , - 5 )$ and $\Delta \phi _ { i j } ^ { \prime } = ( 0 , 0 )$ for all $i , j$ , which obviously satisfies the condition in Theorem 3. 

The sufficient conditions in Theorems 1 and 2 are not necessary for the local injectivity of function $f _ { 2 }$ even if we apply them to the normalized control point displacements. For example, let $\Delta x _ { 0 j } = \Delta x _ { 1 j } = - \Delta x _ { 2 j } = - \Delta x _ { 3 j } = 0 . 6 5$ and $\Delta y _ { i j } = 0$ , for $i , j = 0 , 1 , 2 , 3$ In this case, both of the conditions in Theorems 1 and 2 are violated but function $f _ { 2 }$ is still locally injective. 

However, the bound for the control point displacements in Theorem 1 is tight. Lee et al. [9] presented a control lattice configuration with which function $f _ { 2 }$ is not locally injective when $\begin{array} { r } { \delta _ { x } = \delta _ { y } = \frac { 1 } { K _ { 7 } } } \end{array}$ . In the configuration, $\begin{array} { r } { \Delta x _ { i j } = \Delta y _ { i j } = \frac { 1 } { K _ { 2 } } } \end{array}$ if $i + j \le 3$ and $\begin{array} { r } { \Delta x _ { i j } = \Delta y _ { i j } = - \frac { 1 } { K } \mathrm { ~ i f ~ } i + \bar { j } > 3 \mathrm { ~ f o r ~ } i , j = 0 , 1 , 2 , 3 } \end{array}$ . Then the Jacobian $| J ( f _ { 2 } ) |$ vanishes for the point $( u _ { 0 } , u _ { 0 } )$ at which the function $g _ { 2 }$ has the maximum value $K _ { 2 }$ . For Theorem $^ { 2 }$ , we have not yet fully investigated the tightness of the inequality in it. 

Theorem 2 is more useful than Theorem 1 when $\delta _ { x }$ and $\delta _ { y }$ are different. For example, given a control lattice with $\delta _ { x } = 0 . 6 2$ and $\delta _ { y } = 0$ , we cannot verify the local injectivity of the resulting function $f _ { 2 }$ with Theorem 1. In contrast, Theorem 2 can be used to guarantee that the function $f _ { 2 }$ is locally injective. 

## 4. INJECTIVITY CONDITIONS OF 3D B-SPLINE FUNCTIONS

In this section, we present sufficient conditions for the local injectivity of a 3D uniform cubic B-spline function by expanding the geometric interpretation and the bounding regions presented in Section 3 to 3D space. 

## 4.1. Geometric Interpretation of 3D Injectivity

Let $f _ { 3 }$ be a 3D uniform cubic B-spline function defined by Eq. (2). When $\phi _ { i j k }$ equals $\phi _ { i j k } ^ { 0 } = ( i - 1 , j - 1 , k - 1 )$ for $i , j , k = 0 , 1 , 2 , 3$ , function $f _ { 3 }$ is reduced to an identity function. Let $\Delta \phi _ { i j k }$ be the displacement of control point $\phi _ { i j k }$ from $\phi _ { i j k } ^ { 0 }$ ; that is, $\Delta \phi _ { i j k } =$ $\phi _ { i j k } - \phi _ { i j k } ^ { 0 } = ( \Delta x _ { i j k } , \Delta y _ { i j k } , \Delta z _ { i j k } )$ . Then we have 

$$
f _ {3} (u, v, w) = (u, v, w) + \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \sum_ {k = 0} ^ {3} B _ {i} (u) B _ {j} (v) B _ {k} (w) \Delta \phi_ {i j k}.
$$

Let $\begin{array} { r } { { \bf r } _ { 1 } = ( \frac { \partial x } { \partial u } , \frac { \partial x } { \partial v } , \frac { \partial x } { \partial w } ) , ~ { \bf r } _ { 2 } = ( \frac { \partial y } { \partial u } , \frac { \partial y } { \partial v } , \frac { \partial y } { \partial w } ) } \end{array}$ , and $\begin{array} { r } { \mathbf { r } _ { 3 } = ( \frac { \partial z } { \partial u } , \frac { \partial z } { \partial v } , \frac { \partial z } { \partial w } ) } \end{array}$ denote the row vectors of the Jacobian matrix $J ( f _ { 3 } )$ . Let $D _ { i j k } ^ { u } ( u , v , w ) = B _ { i } ^ { \prime } ( u ) B _ { j } ( v ) B _ { k } ( w ) , D _ { i j k } ^ { v } ( u , v , w ) =$ $B _ { i } ( u ) B _ { i } ^ { \prime } ( v ) B _ { k } ( w )$ , and $D _ { i j k } ^ { w } ( u , v , w ) = B _ { i } ( u ) B _ { j } ( v ) B _ { k } ^ { \prime } ( w )$ . We define $S _ { 3 } ( \mathbf { c } , \delta )$ as a region in $R ^ { 3 }$ such that 

$$
S _ {3} (\mathbf {c}, \delta) = \left\{(x + c _ {x}, y + c _ {y}, z + c _ {z}) \mid x = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \sum_ {k = 0} ^ {3} D _ {i j k} ^ {u} (u, v, w) \delta_ {i j k}, \right.
$$

$$
y = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \sum_ {k = 0} ^ {3} D _ {i j k} ^ {v} (u, v, w) \delta_ {i j k}, z = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \sum_ {k = 0} ^ {3} D _ {i j k} ^ {w} (u, v, w) \delta_ {i j k} \Bigg \},
$$

where $\mathbf { c } = ( c _ { x } , c _ { y } , c _ { z } ) , | \delta _ { i j k } | \leq \delta$ , and $0 \leq u , v , w \leq 1 . \ S _ { 3 } ( \mathbf { c } , \delta )$ is the 3D expansion of the region $S _ { 2 } ( \mathbf { c } , \delta )$ . Let ${ \mathbf { e } } _ { 1 } = ( 1 , 0 , 0 ) , { \mathbf { e } } _ { 2 } = ( 0 , 1 , 0 )$ , and $\mathbf { e } _ { 3 } = ( 0 , 0 , 1 )$ . Figure 8 shows a schematic diagram of the regions $S _ { 3 } ( \mathbf { e } _ { 1 } , \delta _ { x } ) , S _ { 3 } ( \mathbf { e } _ { 2 } , \delta _ { y } )$ , and $S _ { 3 } ( \mathbf { e } _ { 3 } , \delta _ { z } )$ 

Let $\delta _ { x } = \operatorname* { m a x } \{ | \Delta x _ { i j k } | \} , \delta _ { y } = \operatorname* { m a x } \{ | \Delta y _ { i j k } | \} , \mathrm { a n d } \delta _ { z } = \operatorname* { m a x } \{ | \Delta z _ { i j k } | \}$ . The 3D extension of Lemma 1 can easily be proved from the fact that three vectors $\mathbf { r } _ { 1 } , \mathbf { r } _ { 2 }$ , and $\mathbf { r } _ { 3 }$ in $R ^ { 3 }$ are linearly independent if and only if there is no plane passing through the origin that contains the points $\mathbf { r } _ { 1 } , \mathbf { r } _ { 2 }$ , and $\mathbf { r } _ { 3 } . \mathrm { A s }$ in the 2D case, we interchangeably use a 3D vector and a point in $R ^ { 3 }$ 

LEMMA 7. Function $f _ { 3 }$ is locally injective all over the domain ifnoplane simultaneously passes through the origin, $S _ { 3 } ( \mathbf { e } _ { 1 } , \delta _ { x } ) , S _ { 3 } ( \mathbf { e } _ { 2 } , \delta _ { y } )$ , and $S _ { 3 } ( \mathbf { e } _ { 3 } , \delta _ { z } )$ 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/9a82245b-b6aa-4d4d-984a-59f177af59d2/712324eaf23fb3c426c18b2175f0f32e370f3c4a9f621750df07c8397a1e09dd.jpg)



FIG. 8. A schematic diagram of $S _ { 3 } ( \mathbf { e } _ { 1 } , \delta _ { x } ) , S _ { 3 } ( \mathbf { e } _ { 2 } , \delta _ { y } )$ , and $S _ { 3 } ( \mathbf { e } _ { 3 } , \delta _ { z } )$


## 4.2. Bounding Regions of $S _ { 3 } ( \mathbf { c } , \delta )$

Let $B T S ( \mathbf { c } , \delta )$ be a region in $R ^ { 3 }$ defined by 

$$
B T S (\mathbf {c}, \delta) = \left\{(x + c _ {x}, y + c _ {y}, z + c _ {z}) | | x | \leq \frac {3}{2} \delta , | y | \leq \frac {3}{2} \delta , | z | \leq \frac {3}{2} \delta \right\},
$$

where $\mathbf { c } = ( c _ { x } , c _ { y } , c _ { z } )$ . It can be proved in a similar way to Lemma 2 that BTS(c, δ) is a bounding region of $S _ { 3 } ( \mathbf { c } , \delta )$ 

LEMMA 8. $S _ { 3 } ( \mathbf { c } , \delta ) \subset B T S ( \mathbf { c } , \delta )$ 

Let $B T D ( \mathbf { c } , \delta )$ be a region in $R ^ { 3 }$ defined by 

$$
B T D (\mathbf {c}, \delta) = B T X (\mathbf {c}, \delta) \cap B T Y (\mathbf {c}, \delta) \cap B T Z (\mathbf {c}, \delta),
$$

where 

$$
B T X (\mathbf {c}, \delta) = \left\{\left(x + c _ {x}, y + c _ {y}, z + c _ {z}\right) | | x | \leq \frac {3}{2} \delta , | y + z | \leq K _ {2} \delta , | y - z | \leq K _ {2} \delta \right\},
$$

$$
B T Y (\mathbf {c}, \delta) = \left\{(x + c _ {x}, y + c _ {y}, z + c _ {z}) | | y | \leq \frac {3}{2} \delta , | z + x | \leq K _ {2} \delta , | z - x | \leq K _ {2} \delta \right\},
$$

$$
B T Z (\mathbf {c}, \delta) = \left\{\left(x + c _ {x}, y + c _ {y}, z + c _ {z}\right) | | z | \leq \frac {3}{2} \delta , | x + y | \leq K _ {2} \delta , | x - y | \leq K _ {2} \delta \right\},
$$

and $\mathbf { c } = ( c _ { x } , c _ { y } , c _ { z } )$ . Note that $B T Z ( \mathbf { c } , \delta )$ is an extrusion of the 2D region BD(c, δ) in the z-direction. Similarly, $B T X ( \mathbf { c } , \delta )$ and $B T Y ( \mathbf { c } , \delta )$ are extrusions of $B D ( \mathbf { c } , \delta )$ when it is defined in the $y z -$ and zx-planes, respectively. It is simple to show that BTD(c, δ) is a bounding region of $S _ { 3 } ( \mathbf { c } , \delta )$ . 

LEMMA 9. $S _ { 3 } ( { \bf c } , \delta ) \subset B T D ( { \bf c } , \delta )$ 

Proof. It can be shown that $S _ { 3 } ( \mathbf { O } , \delta ) \subset B T Z ( \mathbf { O } , \delta )$ in a way similar to Lemma 3. Also, we can show that $S _ { 3 } ( \mathbf { O } , \delta ) \subset B T X ( \mathbf { O } , \delta )$ and $S _ { 3 } ( \mathbf { O } , \delta ) \subset B T Y ( \mathbf { O } , \delta )$ by using rotations with respect to the x- and y-axes, respectively. 

To obtain a regular octahedron that includes $S _ { 3 } ( \mathbf { c } , \delta )$ , we introduce a constant $K _ { 3 }$ , which is the 3D correspondence of $K _ { 2 }$ 

$$
K _ {3} = \max _ {0 \leq u, v, w \leq 1} \{g _ {3} (u, v, w) \},
$$

where 

$$
g _ {3} (u, v, w) = \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \sum_ {k = 0} ^ {3} \left| D _ {i j k} ^ {u} (u, v, w) + D _ {i j k} ^ {v} (u, v, w) + D _ {i j k} ^ {w} (u, v, w) \right|.
$$

To compute the value of $K _ { 3 }$ , the domain, $\Omega _ { 3 } = \{ ( u , v , w ) \mid 0 \leq u , v , w \leq 1 \}$ , is partitioned into a very dense grid with the grid spacing $1 0 ^ { - 1 0 } . \ \mathrm { W e }$ then evaluate the function $g _ { 3 }$ at every grid point, and the maximum occurs at $( u _ { 0 } , u _ { 0 } , u _ { 0 } )$ , where $u _ { 0 } = 0 . 1 6 4 0 6 6 2 3 4 7$ or $u _ { 0 } = 0 . 8 3 5 9 3 3 7 6 5 3$ . Thus, $K _ { 3 }$ is approximately 2.479472335. 

Let BTO(c, δ) be a region in $R ^ { 3 }$ defined by 

$$
B T O (\mathbf {c}, \delta) = B T P _ {1} (\mathbf {c}, \delta) \cap B T P _ {2} (\mathbf {c}, \delta) \cap B T P _ {3} (\mathbf {c}, \delta) \cap B T P _ {4} (\mathbf {c}, \delta),
$$

where 

$$
\begin{array}{l} B T P _ {1} (\mathbf {c}, \delta) = \{(x + c _ {x}, y + c _ {y}, z + c _ {z}) | | x + y + z | \leq K _ {3} \delta \}, \\ B T P _ {2} (\mathbf {c}, \delta) = \{(x + c _ {x}, y + c _ {y}, z + c _ {z}) | | x + y - z | \leq K _ {3} \delta \}, \\ B T P _ {3} (\mathbf {c}, \delta) = \{(x + c _ {x}, y + c _ {y}, z + c _ {z}) | | x - y + z | \leq K _ {3} \delta \}, \\ B T P _ {4} (\mathbf {c}, \delta) = \{(x + c _ {x}, y + c _ {y}, z + c _ {z}) | | x - y - z | \leq K _ {3} \delta \} \end{array}
$$

and $\mathbf { c } = ( c _ { x } , c _ { y } , c _ { z } )$ . The following lemma shows that $B T O ( \mathbf { c } , \delta )$ is a bounding region of $S _ { 3 } ( \mathbf { c } , \delta )$ 

LEMMA 10. $S _ { 3 } ( { \bf c } , \delta ) \subset B T O ( { \bf c } , \delta ) .$ 

Proof. Consider a 3D rotation $R _ { x y }$ that maps the vector (1, 1, 1) onto the z-axis. Rotation $R _ { x y }$ transforms $B T P _ { 1 } ( { \bf O } , \delta )$ to $R _ { x y } ( B T P _ { 1 } ( { \bf O } , \delta ) )$ , where 

$$
R _ {x y} (B T P _ {1} (\mathbf {O}, \delta)) = \left\{(x ^ {\prime}, y ^ {\prime}, z ^ {\prime}) \mid | z ^ {\prime} | \leq \frac {K _ {3}}{\sqrt {3}} \delta \right\}.
$$

Let $z ^ { \prime }$ be the z-coordinate of the new position when we apply rotation $R _ { x y }$ to a point $( x , y , z ) \in S _ { 3 } ( \mathbf { O } , \delta )$ . Then we have 

$$
\begin{array}{l} | z ^ {\prime} | = \left| \frac {1}{\sqrt {3}} (x + y + z) \right| \\ \leq \frac {1}{\sqrt {3}} \sum_ {i = 0} ^ {3} \sum_ {j = 0} ^ {3} \sum_ {k = 0} ^ {3} \big | D _ {i j k} ^ {u} (u, v, w) + D _ {i j k} ^ {v} (u, v, w) + D _ {i j k} ^ {w} (u, v, w) \big | | \delta_ {i j k} | \\ \leq \frac {K _ {3}}{\sqrt {3}} \delta , \end{array}
$$

which implies $S _ { 3 } ( \mathbf { O } , \delta ) \subset B T P _ { 1 } ( \mathbf { O } , \delta )$ . Similarly, we can show that $S _ { 3 } ( \mathbf { O } , \delta ) \subset B T P _ { 2 } ( \mathbf { O } , \delta )$ $S _ { 3 } ( \mathbf { O } , \delta ) \subset B T P _ { 3 } ( \mathbf { O } , \delta )$ , and $S _ { 3 } ( \mathbf { O } , \delta ) \subset B T P _ { 4 } ( \mathbf { O } , \delta )$ . 

Let $B P H ( \mathbf { c } , \delta )$ be the intersection of BTS(c, δ), BTD(c, δ), and BTO(c, δ): 

$$
B P H (\mathbf {c}, \delta) = B T S (\mathbf {c}, \delta) \cap B T D (\mathbf {c}, \delta) \cap B T O (\mathbf {c}, \delta).
$$

The boundary of BPH(c, δ) consists of 26 faces. Figure 9 illustrates the shape of BPH(O, 1). Figure 9a is the shape of BPH(O, 1) that is seen from the x-axis toward the origin. Note that, due to the symmetry, the shape is the same when BPH(O, 1) is seen from the y- or z-axis. The shape in Fig. 9b is obtained when we look at BPH(O, 1) from the line y = x in the xy-plane toward the origin. Figure 9c shows the shape of BPH(O, 1) with a viewpoint looking downward. In Fig. 9, magenta, yellow, and cyan faces are originally part of the faces of BTS(O, 1), BTD(O, 1), and BTO(O, 1), respectively. It trivially holds that BPH(c, δ) is a polyhedral bounding region of $S _ { 3 } ( \mathbf { c } , \delta )$ 

LEMMA 11. $S _ { 3 } ( { \bf c } , \delta ) \subset B P H ( { \bf c } , \delta )$ 

Let BSP(c, δ) be a spherical region defined by 

$$
B S P (\mathbf {c}, \delta) = \{(x + c _ {x}, y + c _ {y}, z + c _ {z}) \mid x ^ {2} + y ^ {2} + z ^ {2} \leq (A _ {3} \delta) ^ {2} \},
$$

where $\mathbf { c } = ( c _ { x } , c _ { y } , c _ { z } )$ and 

$$
A _ {3} = \sqrt {\left(\frac {3}{2}\right) ^ {2} + \left(K _ {2} - \frac {3}{2}\right) ^ {2} + (K _ {3} - K _ {2}) ^ {2}}.
$$

$B S P ( \mathbf { c } , \delta )$ is the smallest spherical region that encloses $B P H ( \mathbf { c } , \delta )$ . It is obvious that $B S P ( \mathbf { c } , \delta )$ is a bounding region of $S _ { 3 } ( \mathbf { c } , \delta )$ 

LEMMA 12. $S _ { 3 } ( \mathbf { c } , \delta ) \subset B S P ( \mathbf { c } , \delta )$ 

## 4.3. Sufficient Conditions for 3D Injectivity

Now we present sufficient conditions for the local injectivity of a 3D uniform cubic Bspline function. Let $f _ { 3 }$ be the function defined by Eq. (2) and let $\Delta \phi _ { i j k } = \phi _ { i j k } - \phi _ { i j k } ^ { 0 } =$ $( \Delta x _ { i j k } , \Delta y _ { i j k } , \Delta z _ { i j k } )$ for i, j, k = 0, 1, 2, 3. Let $\delta _ { x } = \mathrm { m a x } \{ | \Delta x _ { i j k } | \} , \delta _ { y } = \mathrm { m a x } \{ | \Delta y _ { i j k } | \}$ , and $\delta _ { z } = \operatorname* { m a x } \{ | \Delta z _ { i j k } | \}$ 

THEOREM 4. Function $f _ { 3 }$ is locally injective all over the domain $\begin{array} { r } { i f \delta _ { x } < \frac { 1 } { K _ { 3 } } , \delta _ { y } < \frac { 1 } { K _ { 3 } } } \end{array}$ and $\begin{array} { r } { \delta _ { z } < \frac { 1 } { K _ { 3 } } } \end{array}$ 

Proof. By using the polyhedral bounding region BPH(c, δ) of $S _ { 3 } ( \mathbf { c } , \delta )$ , this theorem can be proved in a way similar to Theorem 1. 

THEOREM 5. Function $f _ { 3 }$ is locally injective all over the domain if $\begin{array} { r } { \delta _ { x } ^ { 2 } + \delta _ { y } ^ { 2 } + \delta _ { z } ^ { 2 } < ( \frac { 1 } { A _ { 3 } } ) ^ { 2 } } \end{array}$ 

Proof. Using the spherical bounding region $B S P ( \mathbf { c } , \delta )$ of $S _ { 3 } ( \mathbf { c } , \delta )$ , this theorem can be proved in a way similar to Theorem 2. 

To normalize the control point displacements, we consider a 3D affine transformation $M _ { 3 }$ . Let $\phi _ { i j k } ^ { \prime }$ be the new position of a control point $\phi _ { i j k }$ when it is transformed by 

$M _ { 3 }$ . We determine the affine transformation $M _ { 3 }$ so that it minimizes the approximation error, $\begin{array} { r } { \sum _ { i = 0 } ^ { 3 } \sum _ { j = 0 } ^ { 3 } \sum _ { k = 0 } ^ { 3 } \| \phi _ { i j k } ^ { \prime } - \phi _ { i j k } ^ { 0 } \| ^ { 2 } } \end{array}$ . Let $\Delta \phi _ { i j k } ^ { \prime } = \phi _ { i j k } ^ { \prime } - \phi _ { i j k } ^ { 0 } = ( \Delta x _ { i j k } ^ { \prime } , \Delta y _ { i j k } ^ { \prime } , \Delta z _ { i j k } ^ { \prime } )$ Let $\delta _ { x } ^ { \prime } = \mathrm { m a x } \{ | \Delta x _ { i j k } ^ { \prime } | \} , \delta _ { y } ^ { \prime } = \mathrm { m a x } \{ | \Delta y _ { i j k } ^ { \prime } | \}$ , and $\delta _ { z } ^ { \prime } = \operatorname* { m a x } \{ | \Delta z _ { i j k } ^ { \prime } | \}$ 

THEOREM 6. Function $f _ { 3 }$ is locally injective all over the domain if the 3D affine transfor mation $M _ { 3 }$ is invertible and $i f \delta _ { x } ^ { \prime } , \delta _ { y } ^ { \prime }$ , and $\delta _ { z } ^ { \prime }$ satisfy one of the conditions $\begin{array} { r } { \delta _ { x } ^ { \prime } < \frac { 1 } { K _ { 3 } } , \delta _ { y } ^ { \prime } < \frac { 1 } { K _ { 3 } } } \end{array}$ and $\begin{array} { r } { \delta _ { z } ^ { \prime } < \frac { 1 } { K _ { 3 } } o r ( \delta _ { x } ^ { \prime } ) ^ { 2 } + ( \delta _ { y } ^ { \prime } ) ^ { 2 } + ( \delta _ { z } ^ { \prime } ) ^ { 2 } < ( \frac { 1 } { A _ { 3 } } ) ^ { 2 } } \end{array}$ 

Proof. By using the affine invariance property of B-splines, this theorem can be proved in a way similar to Theorem 3. 

As in the 2D case, the sufficient conditions in Theorems 4 and 5 are not necessary for the local injectivity of function $f _ { 3 }$ . However, similarly to Theorem 1, Theorem 4 provides a tight bound for the control point displacements. There is a control lattice configuration with which $f _ { 3 }$ is not locally injective when $\begin{array} { r } { \delta _ { x } = \delta _ { y } = \delta _ { z } = \frac { 1 } { K _ { 3 } } } \end{array}$ . In the configuration, $\Delta x _ { i j k } =$ $\begin{array} { r } { \Delta y _ { i j k } = \Delta z _ { i j k } = \frac { 1 } { K _ { 3 } } \mathrm { ~ i f ~ } i + j + k \le 3 } \end{array}$ and $\Delta x _ { i j } = \Delta y _ { i j } = \Delta z _ { i j k } = - \textstyle { \frac { 1 } { K _ { \cdot } } } { \mathrm { ~ i f ~ } } i + j + k > 3$ for i, $j , k = 0 , 1 , 2 , 3$ . Then the Jacobian $\left| J ( f _ { 3 } ) \right|$ vanishes for the point $( u _ { 0 } , u _ { 0 } , u _ { 0 } )$ at which the function $g _ { 3 }$ has the maximum value $K _ { 3 }$ . We have not yet fully investigated the tightness of the inequality in Theorem 5. 

## 5. CONCLUSIONS

In this paper, we have presented sufficient conditions for the local injectivity of 2D and 3D uniform cubic B-spline functions. We first proposed a geometric interpretation of the local injectivity of a uniform cubic B-spline function. Row vectors in the Jacobian matrix are mapped to regions in the space, for which we obtained simple bounding regions. Sufficient conditions represented in terms of control point displacements were finally derived by using the bounding regions. These sufficient conditions are straightforward and easily tested so that they may be useful to guarantee the injectivity of mapping functions in applications such as image warping and morphing, 3D deformation, and volume morphing. 

Future work will involve an investigation of sufficient conditions that consider each control point displacement independently. In this paper, sufficient conditions are represented only in terms of the maximums of the control point displacements in principal directions. The ultimate future goal will be to obtain simple and easy-to-check necessary and sufficient conditions for the injectivity of uniform cubic B-spline functions. 

## ACKNOWLEDGMENTS

This work was supported by the University Research Program of the Ministry of Information and Communication in South Korea (Grant 2NI9890701). Additional support was provided by the Ministry of Education of Korea through the Brain Korea 21 program. 

## REFERENCES



1. R. C. Buck, Advanced Calculus, 3rd ed., McGraw–Hill, New York, 1978. 





2. D. Cohen-Or, A. Solomovic, and D. Levin, Three-dimensional distance field metamorphosis, ACM Trans. Graphics 17(2), 1998, 116–141. 





3. K. Fujimura and M. Makarov, Foldover-free image warping, Graphical Models Image Process. 60, 1998, 100–111. 





4. T. Goodman and K. Unsworth, Injective Bivariate Maps, Technical Report CS94/02, Dundee University, 1994. 





5. M. Hagenlocker and K. Fujimura, CFFD: A tool for designing flexible shapes, Visual Comput. 14(5), 1998, 271–287. 





6. W. M. Hsu, J. F. Hughes, and H. Kaufman, Direct manipulation of free-form deformations, in Proceedings of SIGGRAPH ’92, ACM Comput. Graphics 26(2), 1992, 177–184. 





7. S. Lee, K.-Y. Chwa, J. Hahn, and S. Y. Shin, Image morphing using deformation techniques, J. Visualizat. Comput. Animat. 7(1), 1996, 3–23. 





8. S. Lee, K.-Y. Chwa, S. Y. Shin, and G. Wolberg, Image metamorphosis using snakes and free-form deformations, in Proceedings ofSIGGRAPH ’95, ACM Comput. Graphics, 1995, 439–448. 





9. S. Lee, G. Wolberg, K.-Y. Chwa, and S. Y. Shin, Image metamorphosis with scattered feature constraints, IEEE Trans. Visualizat. Comput. Graphics 2(4), 1996, 337–354. 





10. A. Lerios, C. D. Garfinkle, and M. Levoy, Feature-based volume metamorphosis, in Proceedings of SIGGRAPH ’95, ACM Comput. Graphics, 1995, 449–456. 





11. W. H. Press, S. A. Teukolsky, W. T. Vetterling, and B. P. Flannery, Numerical Recipes in C, 2nd ed., Cambridge Univ. Press, Cambridge, UK, 1992. 





12. T. W. Sederberg and S. R. Parry, Free-form deformation of solid geometric models, ACM Comput. Graphics (Proc. ofSIGGRAPH ’86) 20(4), 1986, 151–160. 





13. G. Strang, Linear Algebra and Its Applications, 3rd ed., Harcourt Brace Jovanovich, San Diego, 1988. 





14. G. Wolberg, Digital Image Warping, IEEE Comput. Soc. Press, Los Alamitos, CA, 1990. 

