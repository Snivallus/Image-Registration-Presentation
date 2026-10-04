# Deformable Medical Image Registration: A Survey

Aristeidis Sotiras*, Member, IEEE, Christos Davatzikos, Senior Member, IEEE, and Nikos Paragios, Fellow, IEEE 

(Invited Paper) 

Abstract—Deformable image registration is a fundamental task in medical image processing. Among its most important applications, one may cite: 1) multi-modality fusion, where information acquired by different imaging devices or protocols is fused to facilitate diagnosis and treatment planning; 2) longitudinal studies, where temporal structural or anatomical changes are investigated; and 3) population modeling and statistical atlases used to study normal anatomical variability. In this paper, we attempt to give an overview of deformable registration methods, putting emphasis on the most recent advances in the domain. Additional emphasis has been given to techniques applied to medical images. In order to study image registration methods in depth, their main components are identified and studied independently. The most recent techniques are presented in a systematic fashion. The contribution of this paper is to provide an extensive account of registration techniques in a systematic manner. 

Index Terms—Bibliographical review, deformable registration, medical image analysis. 

## I. INTRODUCTION

D EFORMABLE registration [1]–[10] has been, along with organ segmentation, one of the main challenges in modern medical image analysis. The process consists of establishing spatial correspondences between different image acquisitions. The term deformable (as opposed to linear or global) is used to denote the fact that the observed signals are associated through a nonlinear dense transformation, or a spatially varying deformation model. 

In general, registration can be performed on two or more images. In this paper, we focus on registration methods that involve two images. One is usually referred to as the source or moving image, while the other is referred to as the target or fixed image. In this paper, the source image is denoted by , while the target image is denoted by . The two images are defined in the image domain and are related by a transformation . 

The goal ofregistration is to estimate the optimal transformation that optimizes an energy of the form 

$$
\mathcal {M} (T, S \circ W) + \mathcal {R} (W).\tag{1}
$$

The previous objective function (1) comprises two terms. The first term, , quantifies the level of alignment between a target image and a source image . Throughout this paper, we interchangeably refer to this term as matching criterion, (dis)similarity criterion or distance measure. The optimization problem consists of either maximizing or minimizing the objective function depending on how the matching term is chosen. 

The images get aligned under the influence of transformation . The transformation is a mapping function of the domain to itself, that maps point locations to other locations. In general, the transformation is assumed to map homologous locations from the target physiology to the source physiology. The transformation at every position $\mathbf { x } \in \Omega$ is given as the addition of an identity transformation with the displacement field , or $W ( \mathbf { x } ) = \mathbf { x } + \mathbf { u } ( \mathbf { x } )$ . The second term, , regularizes the transformation aiming to favor any specific properties in the solution that the user requires, and seeks to tackle the difficulty associated with the ill-posedness of the problem. 

Regularization and deformation models are closely related. Two main aspects of this relation may be distinguished. First, in the case that the transformation is parametrized by a small number of variables and is inherently smooth, regularization may serve to introduce prior knowledge regarding the solution that we seek by imposing task-specific constraints on the transformation. Second, in the case that we seek the displacement of every image element (i.e., nonparametric deformation model), regularization dictates the nature of the transformation. 

Thus, an image registration algorithm involves three main components: 1) a deformation model, 2) an objective function, and 3) an optimization method. The result of the registration algorithm naturally depends on the deformation model and the objective function. The dependency of the registration result on the optimization strategy follows from the fact that image registration is inherently ill-posed. Devising each component so that the requirements of the registration algorithm are met is a demanding process. 

Depending on the deformation model and the input data, the problem may be ill-posed according to Hadamard’s definition of well-posed problems [11]. In probably all realistic scenarios, registration is ill-posed. To further elaborate, let us consider some specific cases. In a deformable registration scenario, one seeks to estimate a vector for every position given, in general, scalar information conveyed by image intensity. In this case, the number of unknowns is greater than the number of constraints. In a rigid setting, let us consider a consider a scenario where two images of a disk (white background, gray foreground) are registered. Despite the fact that the number ofparameters is only 6, the problem is ill-posed. The problem has no unique solution since a translation that aligns the centers of the disks followed by any rotation results in a meaningful solution. 

Given nonlinear and nonconvex objective functions, in general, no closed-form solutions exist to estimate the registration parameters. In this setting, the search methods reach only a local minimum in the parameter space. Moreover, the problem itself has an enormous number of different facets. The approach that one should take depends on the anatomical properties of the organ (for example, the heart and liver do not adhere to the same degree of deformation), the nature of observations to be registered (same modality versus multi-modal fusion), the clinical setting in which registration is to be used (e.g., offline interpretation versus computer assisted surgery). 

An enormous amount of research has been dedicated to deformable registration towards tackling these challenges due to its potential clinical impact. During the past few decades, many innovative ideas regarding the three main algorithmic registration aspects have been proposed. General reviews of the field may be found in [1]–[7], [9]. However due to the rapid progress of the field such reviews are to a certain extent outdated. 

The aim ofthis paper is to provide a thorough overview ofthe advances of the past decade in deformable registration. Nevertheless, some classic papers that have greatly advanced the ideas in the field are mentioned. Even though our primary interest is deformable registration, for the completeness of the presentation, references to linear methods are included as many problems have been treated in this low-degree-of-freedom setting before being extended to the deformable case. 

The main scope of this paper is focused on applications that seek to establish spatial correspondences between medical images. Nonetheless, we have extended the scope to cover applications where the interest is to recover the apparent motion of objects between sequences of successive images (optical flow estimation) [12], [13]. Deformable registration and optical flow estimation are closely related problems. Both problems aim to establish correspondences between images. In the deformable registration case, spatial correspondences are sought, while in the optical flow case, spatial correspondences, that are associated with different time points, are looked for. Given data with a good temporal resolution, one may assume that the magnitude of the motion is limited and that image intensity is preserved in time, optical flow estimation can be regarded as a small deformation mono-modal deformable registration problem. 

The remainder of the paper is organized by loosely following the structural separation ofregistration algorithms to three components: 1) deformation model, 2) matching criteria, and 3) optimization method. In Section II, different approaches regarding the deformation model are presented. Moreover, we also chose to cover in this section the second term of the objective function, the regularization term. This choice was motivated by the close relation between the two parts. In Section III, the first term of the objective function, the matching term, is discussed. The optimization methods are presented in Section IV. In every section, particular emphasis was put on further deepening the taxonomy of registration method by grouping the presented methods in a systematic manner. Section V concludes the paper. 

## II. DEFORMATION MODELS

The choice of deformation model is of great importance for the registration process as it entails an important compromise between computational efficiency and richness of description. It also reflects the class of transformations that are desirable or acceptable, and therefore limits the solution to a large extent. The parameters that registration estimates through the optimization strategy correspond to the degrees of freedom of the deformation model1. Their number varies greatly, from six in the case of global rigid transformations, to millions when nonparametric dense transformations are considered. Increasing the dimensionality of the state space results in enriching the descriptive power of the model. This model enrichment may be accompanied by an increase in the model’s complexity which, in turns, results in a more challenging and computationally demanding inference. Furthermore, the choice of the deformation model implies an assumption regarding the nature of the deformation to be recovered. 

Before continuing, let us clarify an important, from implementation point of view, aspect related to the transformation mapping and the deformation of the source image. In the introduction, we stated that the transformation is assumed to map homologous locations from the target physiology to the source physiology (backward mapping). While from a theoretical point of view, the mapping from the source physiology to the target physiology is possible (forward mapping), from an implementation point of view, this mapping is less advantageous. 

In order to better understand the previous statement, let us consider how the direction of the mapping influences the estimation of the deformed image. In both cases, the source image is warped to the target domain through interpolation resulting to a deformed image. When the forward mapping is estimated, every voxel of the source image is pushed forward to its estimated position in the deformed image. On the other hand, when the backward mapping is estimated, the pixel value of a voxel in the deformed image is pulled from the source image. 

The difference between the two schemes is in the difficulty of the interpolation problem that has to be solved. In the first case, a scattered data interpolation problem needs to be solved because the voxel locations of the source image are usually mapped to nonvoxel locations, and the intensity values of the voxels of the deformed image have to be calculated. In the second case, when voxel locations of the deformed image are mapped to nonvoxel locations in the source image, their intensities can be easily calculated by interpolating the intensity values of the neighboring voxels. 

The rest of the section is organized by following coarsely and extending the classification of deformation models given by Holden [14]. More emphasis is put on aspects that were not covered by that review. 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/41108bf2-41de-4b78-b5a2-883a95e73ab5/4338b53240936ff3b6d9fcbb8b70d34cd52b288b75f52e59668ad3f023ffba9d.jpg)



Fig. 1. Classification of deformation models. Models that satisfy task-specific constraints are not shown as a branch of the tree because they are, in general, used in conjunction with physics-based and interpolation-based models.


Geometric transformations can be classified into three main categories (see Fig. 1): 1) those that are inspired by physical models, 2) those inspired by interpolation and approximation theory, 3) knowledge-based deformation models that opt to introduce specific prior information regarding the sought deformation, and 4) models that satisfy a task-specific constraint. 

Of great importance for biomedical applications are the constraints that may be applied to the transformation such that it exhibits special properties. Such properties include, but are not limited to, inverse consistency, symmetry, topology preservation, diffeomorphism. The value of these properties was made apparent to the research community and were gradually introduced as extra constraints. 

Despite common intuition, the majority of the existing registration algorithms are asymmetric. As a consequence, when interchanging the order ofinput images, the registration algorithm does not estimate the inverse transformation. As a consequence, the statistical analysis that follows registration is biased on the choice of the target domain. 

Inverse Consistency: Inverse consistent methods aim to tackle this shortcoming by simultaneously estimating both the forward and the backward transformation. The data matching term quantifies how well the images are aligned when one image is deformed by the forward transformation, and the other image by the backward transformation. Additionally, inverse consistent algorithms constrain the forward and backward transformations to be inverse mappings of one another. This is achieved by introducing terms that penalize the difference between the forward and backward transformations from the respective inverse mappings. Inverse consistent methods can preserve topology but are only asymptotically symmetric. Inverse-consistency can be violated if another term of the objective function is weighted more importantly. 

Symmetry: Symmetric algorithms also aim to cope with asymmetry. These methods do not explicitly penalize asymmetry, but instead employ one of the following two strategies. In the first case, they employ objective functions that are by construction symmetric to estimate the transformation from one image to another. In the second case, two transformation functions are estimated by optimizing a standard objective function. Each transformation function map an image to a common domain. The final mapping from one image to another is calculated by inverting one transformation function and composing it with the other. 

Topology Preservation: The transformation that is estimated by registration algorithms is not always one-to-one and crossings may appear in the deformation field. Topology preserving/ homeomorphic algorithms produce a mapping that is continuous, onto, and locally one-to-one and has a continuous inverse. The Jacobian determinant contains information regarding the injectivity of the mapping and is greater than zero for topology preserving mappings. The differentiability of the transformation needs to be ensured in order to calculate the Jacobian determinant. Let us note that Jacobian determinant and Jacobian are interchangeably used in this paper and should not be confounded with the Jacobian matrix. 

Diffeomorphism: Diffeomoprhic transformations also preserve topology. A transformation function is a diffeomorphism, if it is invertible and both the function and its inverse are differentiable. A diffeomorphism maps a differentiable manifold to another. 

In the following four subsections, the most important methods of the four classes are presented with emphasis on the approaches that endow the model under consideration with the above desirable properties. 

## A. Geometric Transformations Derived From Physical Models

Following [5], currently employed physical models can be further separated in five categories (see Fig. 1): 1) elastic body models, 2) viscous fluid flow models, 3) diffusion models, 4) curvature registration, and 5) flows of diffeomorphisms. 

1) Elastic Body Models: 

a) Linear Models: In this case, the image under deformation is modeled as an elastic body. The Navier-Cauchy Partial Differential Equation (PDE) describes the deformation, or 

$$
\mu \nabla^ {2} \mathbf {u} + (\mu + \lambda) \nabla (\nabla \cdot \mathbf {u}) + \mathbf {F} = 0\tag{2}
$$

where $\mathbf { F } ( \mathbf { x } )$ is the force field that drives the registration based on an image matching criterion, refers to the rigidity that quantifies the stiffness of the material and is Lamés first coefficient. 

Broit [15] first proposed to model an image grid as an elastic membrane that is deformed under the influence of two forces that compete until equilibrium is reached. An external force tries to deform the image such that matching is achieved while an internal one enforces the elastic properties of the material. 

Bajcsy and Kovacic [16] extended this approach in a hierarchical fashion where the solution ofthe coarsest scale is up-sampled and used to initialize the finer one. Linear registration was used at the lowest resolution. 

Gee and Bajscy [17] formulated the elastostatic problem in a variational setting. The problem was solved under the Bayesian paradigm allowing for the computation of the uncertainty of the solution as well as for confidence intervals. The finite element method (FEM) was used to infer the displacements for the element nodes, while an interpolation strategy was employed to estimate displacements elsewhere. The order of the interpolating or shape functions, determines the smoothness of the obtained result. 

Linear elastic models have also been used when registering brain images based on sparse correspondences. Davatzikos [18] first used geometric characteristics to establish a mapping between the cortical surfaces. Then, a global transformation was estimated by modeling the images as inhomogeneous elastic objects. Spatially-varying elasticity parameters were used to compensate for the fact that certain structures tend to deform more than others. In addition, a nonzero initial strain was considered so that some structures expand or contract naturally. 

In general, an important drawback ofregistration is that when source and target volumes are interchanged, the obtained transformation is not the inverse of the previous solution. In order to tackle this shortcoming, Christensen and Johnson [19] proposed to simultaneously estimate both forward and backward transformations, while penalizing inconsistent transformations by adding a constraint to the objective function. Linear elasticity was used as regularization constraint and Fourier series were used to parametrize the transformation. 

the inconsistency error, they proposed a unidirectional approach that couples the forward and backward transformation and provides inverse consistent transformations by construction. The coupling was performed by modeling the backward transformation as the inverse of the forward. This fact was also exploited during the optimization of the symmetric energy by only following the gradient direction of the forward mapping. 

He and Christensen [21] proposed to tackle large deformations in an inverse consistent framework by considering a sequence of small deformation transformations, each modeled by a linear elastic model. The problem was symmetrized by considering a periodic sequence of images where the first (or last) and middle image are the source and target respectively. The symmetric objective function thus comprised terms that quantify the difference between any two successive pairs of images. The inferred incremental transformation maps were concatenated to map one input image to another. 

b) Nonlinear Models: An important limitation of linear elastic models lies in their inability to cope with large deformations. In order to account for large deformations, nonlinear elastic models have been proposed. These models also guarantee the preservation of topology. 

Rabbitt et al. [22] modeled the deformable image based on hyperelastic material properties. The solution of the nonlinear equations was achieved by local linearization and the use of the Finite Element method. 

Pennec et al. [23] dropped the linearity assumption by modeling the deformation process through the St Venant-Kirchoff elasticity energy that extends the linear elastic model to the nonlinear regime. Moreover, the use of log-Euclidean metrics instead of Euclidean ones resulted in a Riemannian elasticity energy which is inverse consistent. Yanovsky et al. [24] proposed a symmetric registration framework based on the St Venant-Kirchoff elasticity. An auxiliary variable was added to decouple the regularization and the matching term. Symmetry was imposed by assuming that the Jacobian determinants of the deformation follow a zero mean, after log-transformation, log-normal distribution [25]. 

Droske and Rumpf [26] used an hyperelastic, polyconvex regularization term that takes into account the length, area and volume deformations. Le Guyader and Vese [27] presented an approach that combines segmentation and registration that is based on nonlinear elasticity. The authors used a polyconvex regularization energy based on the modeling of the images under deformation as Ciarlet-Geymonat materials [28]. Burger et al. [29] also used a polyconvex regularization term. The authors focused on the numerical implementation of the registration framework. They employed a discretize-then-optimize approach [9] that involved the partitioning voxels to 24 tetrahedra. 

2) Viscous Fluid Flow Models: In this case, the image under deformation is modeled as a viscous fluid. The transformation is governed by the Navier-Stokes equation that is simplified by assuming a very low Reynold’s number flow 

$$
\mu_ {f} \nabla^ {2} \mathbf {v} + (\mu_ {f} + \lambda_ {f}) \nabla (\nabla \cdot \mathbf {v}) + \mathbf {F} = 0.\tag{3}
$$

Leow et al. [20] took a different approach to tackle the incon- These models do not assume small deformations, and thus are sistency problem. Instead of adding a constraint that penalizes able to recover large deformations [30]. The first term of the Authorized licensed use limited to: FUDAN UNIVERSITY. Downloaded on October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

Navier-Stokes equation (3), constrains neighboring points to deform similarly by spatially smoothing the velocity field. The velocity field is related to the displacement field as ${ \bf { v } } ( { \bf { x } } ; t ) =$ $\partial _ { t } \mathbf { u } ( \mathbf { x } ; t ) + ( \nabla \mathbf { u } ( \mathbf { x } ; t ) \mathbf { v } ( \mathbf { x } ; t ) )$ . The velocity field is integrated in order to estimate the displacement field. The second term allows structures to change in mass while $\mu _ { f }$ and $\lambda _ { f }$ are the viscosity coefficients. 

Christensen et al. [30] modeled the image under deformation as a viscous fluid allowing for large magnitude nonlinear deformations. The PDE was solved for small time intervals and the complete solution was given by an integration over time. For each time interval a successive over-relaxation (SOR) scheme was used. To guarantee the preservation of topology, the Jacobian was monitored and each time its value fell under 0.5, the deformed image was regridded and a new one was generated to estimate a transformation. The final solution was the concatenation of all successive transformations occurring for each regridding step. In a subsequent work, Christensen et al. [31] presented a hierarchical way to recover the transformations for brain anatomy. Initially, global affine transformation was performed followed by a landmark transformation model. The result was refined by fluid transformation preceded by an elastic registration step. 

An important drawback ofthe earliest implementations ofthe viscous fluid models, that employed SOR to solve the equations, was computational inefficiency. To circumvent this shortcoming, Christensen et al. employed a massive parallel computer implementation in [30]. Bro-Nielsen and Gramkow [32] proposed a technique based on a convolution filter in scalespace. The filter was designed as the impulse response of the linear operator $L = \mu _ { f } \Delta { \mathbf u } + ( \mu _ { f } + \lambda _ { f } ) \nabla ( \nabla \cdot { \mathbf v } )$ defined in its eigen-function basis. Crun et al. [33] proposed a multi-grid approach towards handling anisotropic data along with a multiresolution scheme opting for first recovering coarse velocity estimations and refining them in a subsequent step. Cahill et al. [34] showed how to use Fourier methods to efficiently solve the linear PDE system that arises from (3) for any boundary condition. Furthermore, Cahill et al. extended their analysis to show how these methods can be applied in the case of other regularizers (diffusion, curvature and elastic) under Dirichlet, Neumann, or periodic boundary conditions. 

Wang and Staib [35] used fluid deformation models in an atlas-enhanced registration setting while D’Agostino et al. tackled multi-modal registration with the use of such models in [36]. More recently, Chiang et al. [37] proposed an inverse consistent variant of fluid registration to register Diffusion Tensor images. Symmetrized Kullback-Leibler (KL) divergence was used as the matching criterion. Inverse consistency was achieved by evaluating the matching and regularization criteria towards both directions. 

3) Diffusion Models: In this case, the deformation is modeled by the diffusion equation 

$$
\Delta \mathbf {u} + \mathbf {F} = 0.\tag{4}
$$

Let us note that most ofthe algorithms, based on this transformation model and described in this section, do not explicitly state the (4) in their objective function. Nonetheless, they exploit the fact that the Gaussian kernel is the Green’s function ofthe diffusion equation (4) (under appropriate initial and boundary conditions) to provide an efficient regularization step. Regularization is efficiently performed through convolutions with a Gaussian kernel. 

Thirion, inspired by Maxwell’s Demons, proposed to perform image matching as a diffusion process [38]. The proposed algorithm iterated between two steps: 1) estimation of the demon forces for every demon (more precisely, the result of the application of a force during one iteration step, that is a displacement), and 2) update of the transformation based on the calculated forces. Depending on the way the demon positions are selected, the way the space of deformations is defined, the interpolation method that is used, and the way the demon forces are calculated, different variants can be obtained. The most suitable version for medical image analysis involved 1) selecting all image elements as demons, 2) calculating demon forces by considering the optical flow constraint, 3) assuming a nonparametric deformation model that was regularized by applying a Gaussian filter after each iteration, and 4) a trilinear interpolation scheme. The Gaussian filter can be applied either to the displacement field estimated at an iteration or the updated total displacement field. The bijectivity ofthe transformation was ensured by calculating for every point the difference between its initial position and the one that is reached after composing the forward with the backward deformation field, and redistributing the difference to each field. The bijectivity ofthe transformation can also be enforced by limiting the maximum length of the update displacement to half the voxel size and using composition to update the transformation. Variants for the contour-based registration and the registration between segmented images were also described in [38]. 

Most ofthe algorithms described in this section were inspired by the work ofThirion [38] and thus could alternatively be classified as “Demons approaches.” These methods share the iterative approach that was presented in [38] that is, iterating between estimating the displacements and regularizing to obtain the transformation. This iterative approach results in increased computational efficiency. As it will be discussed later in this section, this feature led researchers to explore such strategies for different PDEs. 

The use of Demons, as initially introduced, was an efficient algorithm able to provide dense correspondences but lacked a sound theoretical justification. Due to the success of the algorithm, a number of papers tried to give theoretical insight into its workings. Fischer and Modersitzki [39] provided a fast algorithm for image registration. The result was given as the solution of linear system that results from the linearization of the diffusion PDE. An efficient scheme for its solution was proposed while a connection to the Thirion’s Demons algorithm [38] was drawn. 

Pennec et al. [40] studied image registration as an energy minimization problem and drew the connection of the Demons algorithm with gradient descent schemes. Thirion’s image force based on optical flow was shown to be equivalent with a second order gradient descent on the Sum of Square Differences (SSD) matching criterion. As for the regularization, it was shown that the convolution of the global transformation with a Gaussian kernel corresponds to a single step of a first order gradient descent of a functional that penalizes the remainder of the transformation after convolving it with a high-pass filter. 

Vercauteren et al. [41] adopted the alternate optimization framework that Cachier et al. [42] proposed, to relate symmetric Demons forces with the efficient second-order minimization (ESM) [43]. In this framework, an auxiliary variable was used to decouple the matching and regularization terms. Matching was performed by minimizing the data term through ESM optimization while regularization was achieved by Gaussian smoothing. 

In [44], Vercauteren et al. proposed a variant of Thirion’s algorithm endowed with the diffeomorphic property. In contrast to classical Demons approaches, in every iteration of the algorithm an update field is estimated. In order to estimate the current transformation, a compositional update rule is used between the previous estimate and the exponential map of the update field. The exponential map is efficiently calculated by using the scaling and squaring method [45], [46] and the composition of displacement fields. The exponentiation of the displacement field ensures the diffeomorphism of the mapping. 

To further facilitate the use of the Demons algorithm in anatomical computational studies, Vercauteren et al. [47] extended Demons to be symmetric. Initially, it was shown how the complete spatial transformation can be represented in the log-domain. Subsequently, a symmetric extension was provided by averaging the forward and backward forces that were computed separately. 

The efficiency of this two-step iterative strategy spurred research interest in seeking a mathematical justification of the smoothing step to allow for deformations bearing different physical properties [32], [48]–[50]. 

Stefanescu et al. presented a way to perform adaptive smoothing by taking into account knowledge regarding the elasticity of tissues in [51]. A nonstationary diffusion filter was used to smooth less inside areas where greater deformations were expected and smooth more inside objects where coherence should be preserved. The authors also proposed to take into account the local image gradient content during smoothing. In areas with large image gradients where the local confidence for the established correspondences is higher, smoothing is scaled down. On the contrary, smoothing is scaled up in homogeneous areas. 

Cahill et al. [48] showed that curvature and fluid registration can be formulated as two coupled diffusion equations. Their stationary solution may be approached via successive Gaussian convolutions, thus yielding a Demons algorithm for these cases. In a subsequent work, Cahill et al. [49] showed how to extend the curvature regularization to consider local image gradient content. The authors proposed a coupled PDE system whose stationary solution can be attained by consecutive convolutions with the Green’s function of the diffusion equation. 

In another example, Mansi et al. [50] introduced a physical constraint in the registration process to estimate the myocardium strain from Cine-MRI. The logDemons algorithm [47] was endowed with the incompressibility constraint by making the velocity field divergence-free. This was achieved by solving the Poisson equation under 0-Dirichlet boundary conditions within a subdomain of the image showing the myocardium. 

The earliest registration methods of this family of models used an SSD criterion to drive the matching. As a consequence, they were appropriate for mono-modal image registration. Subsequent approaches coped with the multi-modal registration problem. Guimond et al. [52] proposed a method that alternates between Demons based registration and intensity correction. Other efforts include the encoding of similarity metrics such as normalized mutual information by Tristán-Vega et al. [53] and Modat et al. [54]. 

The application of the Demons algorithm is not limited to scalar images and has been extended to multi-channel images [55], diffusion tensor ones [56], as well as different geometries [57]. Peyrat et al. used multi-channel Demons to register time-series of cardiac images by enforcing trajectory constraints in [55]. Each time instance was considered as a different channel while the estimated transformation between successive channels was considered as constraint. Yeo et al. [56] derived Demons forces from the squared difference between each element of the Log-Euclidean transformed tensors while taking into account the reorientation introduced by the transformation. Finally, the Demons framework was employed to register cortical surfaces parametrized as spheres by Yeo et al. [56]. To generalize Demons on the sphere, a method was introduced to measure the distance between two transformations and to regularize the transformation. 

4) Curvature Registration: In this case, the deformation is modeled by the following equilibrium equation: 

$$
\Delta^ {2} \mathbf {u} + \mathbf {F} = 0.\tag{5}
$$

This regularization scheme does not penalize affine linear transformations. As a consequence, unless an initial significant misalignment in space is present, these registration frameworks do not necessarily require an additional affine linear preregistration step. 

Fischer and Modersitzki used this constraint in [58], [59]. To solve (5), the Gâteaux derivatives with respect to the data and regularization terms were calculated and a finite difference scheme was employed to solve the resulting PDE. Neumann boundary conditions were used since they result in a highly structured matrix problem that can be solved efficiently. Despite this fact, the resulting underlying function space penalizes the affine linear displacements as pointed out by Henn in [60]. Thus, Henn proposed to include second-order terms as boundary conditions in the energy and applied a semi-implicit time discretization scheme to solve the full curvature registration problem. 

Glocker et al. [61] used an approximation of the curvature penalty in the case of parametric grid-based deformation models. The approximation was derived by simultaneously examining the displacements of two neighboring grid nodes while the third was assumed to be fixed. Beuthien et al. [62], inspired by the approach presented in [32] for the viscous fluid registration scenario, proposed another way to solve the curvature based registration problem. Instead ofdevising a numerical scheme to solve the PDE that results from the equilibrium equa-October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

tion (5), recursive convolutions with an appropriate Green’s function were used. 

5) Flows of Diffeomorphisms: Flows of diffeomorphisms have also been proposed to model the deformation. In this case, the deformation is modeled by considering its velocity over time according to the Lagrange transport equation [30], [63], [64]. The regularization term constrains the velocity field to be smooth 

$$
\mathcal {R} = \int_ {0} ^ {1} | | \mathbf {v} _ {t} | | _ {V} ^ {2} d t.\tag{6}
$$

$\Vert \cdot \Vert _ { V }$ is a norm on the space $V$ of smooth velocity vector fields defined as $\| f \| _ { V } ~ = ~ \| D f \| _ { L _ { 2 } }$ , where is a differential operator and $\| \cdot \| _ { L _ { 2 } }$ is the $L _ { 2 }$ norm of square integrable functions. Choosing a kernel associated with $V$ allows for the modeling of different types of spatial regularization [63]. While most often a single Gaussian kernel is used [65], it is possible to use multiple kernels and smooth the deformations adaptively at different scales [65], [66]. Lastly, the fact that the velocity field varies over time allows for the estimation of large deformations [67]. 

This framework, known as large deformation diffeomorphic metric mapping (LDDMM), allows for the definition of a distance between images or sets of points [68], [69]. The distance between these elements is defined as a geodesic, according to a metric, that connects them and can be used for studies of anatomical variability [70]. A number of theoretical aspects of this framework and especially the ones related with computational analysis were further developed in [71]–[75]. The interested reader is referred to [76] for an overview of its evolution and the corresponding equations. 

The LDDMM framework has been extended to solve a number of problems. Among its extensions, one may cite volume registration for scalar [67], [77]–[79] vector- [80] and tensor-valued data [81], point-matching [68], point-matching on spheres [82], matching sets of unlabeled points [83]–[85], shape-matching [65], [86], curve-mapping [87]–[90], and hybrid registration [91], [92]. 

Even though the LDDMM framework provides diffeomorphic transformations, it is not symmetric. To encode the symmetric property a number of approaches have been proposed [77], [78], [93]. Beg and Khan [77] focused on providing symmetric data terms. Younes [93] also discussed ways to render the alignment process symmetric while Avants et al. [78] presented a symmetric LDDMM registration process driven by cross-correlation. 

The mathematical rigor of the LDDMM framework comes at an important cost. The fact that the velocity field has to be integrated over time results in high computational and memory demands. Moreover, the gradient descent scheme that is usually employed to solve the optimization problem ofthe geodesic path estimation converges slowly [79]. More efficient optimization techniques for the LDDMM have been investigated in [79], [94], [95]. 

Cotter and Holm presented an approach that involves a particle mesh method in [95]. Marsland and McLachlan [94] formulated the problem in a PDE framework and used a particle method to solve for the diffeomorphism. More recently, Ashburner and Friston [79] gave a Gauss-Newton implementation of the algorithm in [95]. These approaches were based on the fact that the initial velocity field is sufficient to calculate the intermediate and final deformations. In other words, the diffeomorphism is parametrized by the initial velocity field. These calculations are possible by reformulating the initial boundary problem to an initial value one. The initial conditions comprise the initial velocity and the starting position. The optimization opts to estimate the initial velocity field that best aligns the images. This approach is known as geodesic shooting. 

An alternative way to efficiently calculate diffeomorphisms involves the simplification of the problem by decreasing its degrees of freedom. Stationary velocity fields [96] have been used towards this direction. Despite being limited with respect to the diffeomorphisms that they can capture, stationary velocity fields are a common choice among many researchers [97]–[100]. 

Hernandez et al. followed this approach and used stationary Ordinary Differential Equations (ODEs) in the LDDMM framework [101]. Ashburner [97] assumed the velocity field to be constant over time in order to propose a fast diffeomorphic image registration that was based on either membrane, bending or linear elastic energy. The solution was estimated through integration over time by composing successive solutions. Given an even number of steps, this was performed efficiently by a scaling and squaring approach [45], [46]. Furthermore, the exponential of the flow field was used to guarantee that the inferred mapping is diffeomorphic. The energy was optimized using the Levenberg-Marquardt algorithm coupled with a full multi-grid approach to efficiently compute its update step. 

## B. Geometric Transformations Derived From Interpolation Theory

Rather than being motivated by a physical model, the models of this class are derived from either interpolation theory or approximation theory. In interpolation theory, displacements, considered known in a restricted set of locations in the image, are interpolated for the rest of the image domain. In approximation theory, we assume that there is an error in the estimation of displacements. Thus, the transformation smoothly approximates the known displacements rather than taking the exact same values. These models are rich enough to describe the transformations that are present in image registration problems, while having low degrees of freedom and thus facilitating the inference of the parameters. Among the most important families of interpolation strategies, one may cite (see Fig. 1): 1) radial basis functions, 2) elastic body splines, 3) free-form deformations, 4) basis functions from signal processing, and 5) piecewise affine models. 

1) Radial Basis Functions: One of the most important families of interpolation strategies is that of radial basis functions (RBFs), where the value at an interpolation point is given as function of its distance from the known sample $\mathbf { p } ,$ or 

$$
\mathbf {u} (\mathbf {x}) = \sum_ {i = 1} ^ {N} \omega_ {i} \phi (\| \mathbf {x} - \mathbf {p} _ {i} \|).\tag{7}
$$

Zagorchev and Goshtasby presented an evaluation study comparing RBFs used as transformation functions in nonrigid image registration in [102]. More recently, Yang et al. [103] presented an analysis with respect to the ability of RBFs to preserve topology. An important property of RBFs is that they are able to interpolate a deformation field from irregularly placed known values. A common property of most RBFs, that are described in this section, is their global support. Knowing the displacement at one point influences the values of points in the whole image domain. As a consequence, interpolation in sparsely populated areas is feasible. On the other hand, this behavior is undesirable when seeking local transformations. In order to counter it, sufficient landmarks are required in the regions of interest. 

Bookstein proposed the use of thin-plate splines (TPS) for image registration in [104], [105]. TPS minimize the bending energy assuming infinite boundary conditions. The solution is given in a closed-form and its uniqueness is guaranteed in most cases. Nonetheless, TPS, as proposed by Bookstein, are known to exhibit certain shortcomings. The transformation from one image domain to another is not inverse consistent [106]. Moreover, their support is global, which hinders the recovery of local image warpings [107]–[109]. Furthermore, TPS do not take into consideration possible errors in the estimation of the displacements in the landmark positions [110]. Lastly, as the number of points increases, the interpolation becomes computationally demanding [111]. A number of researchers have worked to lessen the importance of these shortcomings [106]–[111]. 

In [106], Johnson and Christensen tackled the inverse inconsistency problem. They considered the minimization of the bending energy under cyclic boundary conditions in an effort to account for the great consistency error that they observed in the boundary of the images. Additionally, a term that penalizes the consistency error was introduced in the objective function to render the registration inverse consistent. 

Li et al. coped with the problem of the global nature of TPS in [107]. TPS were constructed in such a way that their support is restricted locally. In a subsequent work, Yang et al. [108] defined the support of each point in an adaptive way by taking into consideration the distribution of the points in the image domain. These approaches [107], [108] were based on heuristics and a truncation ofthe original basis, to limit the influence ofthe control points. Rohr and Wörz [109] introduced a variant of TPS which assumes that the forces that act at the landmarks, also influence the region around them. These forces are described by a Gaussian function of the radial distance from the landmark instead of a Dirac delta function as in the classical TPS. The parametrization of the forces by the standard deviation of the Gaussian function allows for the control of the locality of the transformation. 

Rohr et al. [110] proposed to take into consideration the landmark localization error when estimating the dense deformation field through the use of approximating thin-plate splines. The authors proposed to weaken the interpolation constraint and estimate the transformation by minimizing a functional that weights the approximation error according to the (isotropic or anisotropic) landmark position estimation error. The approximation problem admits an analytical solution that consists of the same basis functions as the interpolation problem. 

Three ways to address the computational problems related with the presence of a great number of landmarks were studied by Donato and Belongie [111]. The straightforward approach of sub-sampling the points was compared to two more elaborated ones that use either a subset of the basis functions or a matrix approximation technique based on the Nyström method. The more sophisticated methods were shown to outperform the naive approach in terms of mean squared error. The matrix approximation method was also shown to be useful when principal warp analysis was taken into account. 

Marsland and Twining [69], [112] employed Clamped-Plate splines for groupwise registration and groupwise analysis of deformable registrations. Clamped-plate splines minimize the same energy as TPS though under specific boundary conditions. Camion and Younes introduced goedesic interpolating splines (GIS) following the LDDMM framework [113]. The dense deformation field that results from the interpolation with these splines is diffeomorphic. Younes extended this method to combine GIS with affine transformations in [114] while two ways to calculate them were presented by Mills et al. [115]. 

Ruprecht et al. have proposed another family ofRBFs, that of multi-quadratics, that has global support [116]. Little et al. extended this approach to cope with the presence of a rigid object [117]. 

Arad et al. [118] suggested the use of Gaussian functions to parametrize the deformation. The choice of an appropriate Gaussian kernel allows for the control of their spatial influence. By choosing a small size for the Gaussian kernel, their influence can be greatly restricted and thus local displacements may be recovered. A recent example of the use of this deformation model in brain registration can be found in [119]. 

Zagorchev and Goshtasby [102] investigated the use of the normalized weighted average of sparse displacements to create dense deformation fields. Despite the global support of the control points, the locality of the transformation can be adapted by choosing an appropriate weighting function. 

In medical image analysis, the presence of different anatomical structures characterized by different properties and the subsequent need to recover local deformations render the previous models not well suited. To cope successfully with such cases, interpolation methods where control points have spatially limited influence are appropriate. 

Fornefett et al. [120] investigated the use of Wendland functions [121], [122] that exhibit the desired locality property, for deformable registration. Other local support radial basis functions include the $C ^ { 2 }$ smooth Wu functions [123] and the functions proposed by Buhmann [124]. Rohde et al. [125] applied the Wu functions in image registration and derived bounds for the basis function’s coefficients so that the Jacobian of the computed transformation remains positive. 

More recently, Siddiqui et al. [126] defined a new model based on the cosine function. Contrary to what is claimed in the paper, the new model is not positive definite [127]. A realvalued, continuously differentiable function is called positive definite on a neighborhood ofthe origin, ifit is zero for the origin and greater than zero for the rest of the points in the neighborhood. The positive definiteness of the functions is important because it guarantees that the system oflinear equations, that arises October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

when estimating the coefficients of the interpolation problem, is solvable for all possible sets of pairs of corresponding landmarks in the two image domains, which are not colinear in and coplanar in [120]. Lowitzsch [128] introduced a class ofRBFs that are vector-valued analogues ofthe Wendland functions [121], [122]. This class of RBFs provide interpolated displacement fields that are divergence free. 

Yang et al. [103] compared the previous locally constrained radial basis functions by using transformations on random point sets, artificial images and medical images. 

2) Elastic Body Splines: Splines, though mainly inspired by interpolation and approximation theory, may also be inspired by physical models. Such is the case ofElastic Body Splines (EBS), which were introduced by Davis et al. [129]. These splines are solutions of the Navier-Cauchy equilibrium equation for a homogeneous isotropic elastic body subjected to forces. When the force field that drives the registration based on the landmark correspondences is given as a radial symmetric function of the distance from the landmark, one can solve the equation analytically. 

Kohlrausch et al. [130] extended the previous work by considering forces that are given as a Gaussian function of the distance from the landmark (Gaussian EBS). The size ofthe kernel of the Gaussian can be used to parametrize the compactness of the model’s support. As a result, the transformation model can cope better with local deformations. An analytic solution for the equilibrium equation also exists for this type of force field. 

Wörz and Rohr extended Gaussian EBS in [131]. Instead of opting for an exact interpolation, an approximation strategy was employed to account for errors in the landmark displacements. The PDE was extended to incorporate Gaussian forces that were weighted by the localization uncertainty. The uncertainties, depending on their isotropic or anisotropic nature, were represented as either scalar weights or matrices. An analytic solution was obtained for the extended equation. 

3) Free Form Deformations: Free-form deformations (FFDs) is one of the most common types of transformation models in medical image registration. A rectangular grid $G \ = \ K _ { x } \times K _ { y } \times K _ { z }$ is superimposed on the image (size $N _ { x } \times N _ { y } \times N _ { z } , K _ { x } \ll N _ { x } , K _ { y } \ll N _ { y } , K _ { z } \ll N _ { z } )$ that gets deformed under the influence of the control points. The dense deformation is given as a summation of tensor products of univariate splines. FFDs were first popularized in the computer graphics community [132], [133] but gained wide acceptance in the medical image analysis community when coupled with cubic- splines [134]–[137]. 

The displacement field is given as 

$$
\mathbf {u} (\mathbf {x}) = \sum_ {l = 0} ^ {3} \sum_ {m = 0} ^ {3} \sum_ {n = 0} ^ {3} B _ {l} (\mu_ {x}) B _ {m} (\mu_ {y}) B _ {n} (\mu_ {z}) \mathbf {d} _ {i + l, j + m, k + n}\tag{8}
$$

where $i = \lfloor x / N _ { x } \rfloor - 1 , j = \lfloor y / N _ { y } \rfloor - 1 , k = \lfloor z / N _ { z } \rfloor - 1 , \mu _ { x } =$ $x / N _ { x } - \lfloor x / N _ { x } \rfloor , \mu _ { y } = y / N _ { y } - \lfloor y / N _ { y } \rfloor$ and $\mu _ { z } ~ = ~ z / N _ { z } ~ - ~$ $\lfloor z / N _ { z } \rfloor . B _ { l }$ represents the th basis function ofthe -spline and denotes displacement. This transformation model is simple and can efficiently provide smooth deformations. Moreover, it requires few degrees of freedom to describe local deformations. 

While in general the transformations that result from cubic -spline FFDs are smooth, the preservation of topology is not guaranteed. Rueckert et al. [138] imposed the hard constraints proven in [139] to produce diffeomorphic deformation fields. The required condition is that the maximum displacement should not be greater than four tenths of the grid spacing. Preservation of topology may also be ensured through the use of soft constraints (see Section II-D1). 

Many extensions of FFDs have been proposed in the literature. While FFDs are usually uniform, nonuniform approaches have been proposed. Schnabel et al. [140] proposed to use multilevel B-splines. In this case, the transformation was given as a summation of the individual transformations of each level. The authors proposed to assign to every control point a status, either active or passive, in order to simulate a nonuniform control point distribution. Active control points were allowed to move, while passive control points remained fixed. Wang and Jiang [141] employed nonuniform rational -splines (NURBS) to perform medical image registration in an adaptive focus manner. Shi et al. [142] used the multi-level B-splines model of [140] while imposing that only a sparse subset of the control points is active. 

Noblet et al. [143] presented a symmetric extension of FFDs. The authors assumed that both images deform toward a common domain under the influence of two isomorphic grids. The common domain was assumed to be in an equal distance from the source and the target. Given the parametric nature of the transformation, this results in constraining the displacements of the corresponding nodes in the two grids to sum to zero. Moreover, in order to calculate the mapping from one image domain to the other, the respective estimated mappings toward the common domain should be invertible. Feng et al. [144] proposed an inverse consistent method based on FFDs. The proposed method did not require the inversion of the deformation field. It examined how well the composition of the two transformations mapped back to the image domain. Sotiras and Paragios [145] used a similar model to [143]. The two models differed in the way the invertibility ofthe mappings was guaranteed, and the fact that in [145], the registration problem was formulated as a discrete labeling one. 

FFDs have been extended to tackle multiple-image registration where hard constraints are employed to define a reference domain [146]–[149]. Moreover, the transformation model has been extended to the spatio-temporal domain where -splines are also used for the temporal axis [150]–[152]. 

4) Basis Functions From Signal Representation: Inspired by the mathematical tools that are available to represent and analyze signals, many researchers have used Fourier and Wavelet analysis to model transformations. An important reason to use them is the fact that they can naturally provide a multi-resolution decomposition of the displacement field. This is a useful property for the coarse-to-fine schemes that are commonly applied in medical image registration to ease the computations and handle large deformations. 

Christensen and Johnson employed a Fourier-based transformation scheme in their consistent registration framework [19]. The Fourier series representation of the transformation simplifies the linear elasticity constraint, thus allowing an efficient numerical implementation. Ashburner and Friston [153] tackled October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

nonlinear registration by employing a transformation model that was parametrized as a linear combination of discrete cosine turansform basis functions. The separable nature ofthe basis functions was exploited by the authors to accelerate calculations. 

Fourier basis functions are well localized in the frequency domain. On the contrary, they are not localized at all in the spatial domain. Wavelet basis functions, being localized in both domains, can model local deformations more efficiently than Fourier basis [154]. 

Amit [154] presented two variational approaches for image matching. In the first case, the transformation was parametrized with respect to the Fourier basis, while in the second case, it was parametrized with respect to a wavelet basis. The reported experimental results indicated that the second method was able to capture local deformations with more accuracy than the Fourier method. Wu et al. [155] used a wavelet-based deformation model. The Cai-Wang wavelet was employed to generate a multi-resolution description in Sobolev space yielding intrinsically smooth deformations. Based on this model, the authors were able to treat global and local information simultaneously in a coarse-to-fine approach. Gefen et al. [156] modeled the deformation field with a finite-supported, semi-orthogonal wavelet toward tackling the problem of aligning rat brain histological images. In order to ease the optimization burden, the authors exploited the natural multi-resolution and multi-band decomposition of the wavelet coefficients. The transformation parameters were first inferred for low resolution levels, separately for each subband, before proceeding to finer resolution levels. 

Musse et al. [157] presented a topology-preserving multi-resolution approach for images. The authors used nonorthogonal Riesz basis of polynomial splines due to their compactness. The topology was preserved by controlling the Jacobian through hard linear constraints. Noblet et al. extended this approach to the domain in [158] and further validated it in [159]. In the case, the same multi-resolution framework was used, though the topology could not be preserved by satisfying linear constraints. This was made possible by solving a constrained optimization problem where the Jacobian was enclosed between two user specified bounds. Cathier [160] used the same wavelet basis as in [155] to decompose the transformation in a multi-resolution fashion. An $L _ { 1 }$ penalty on the wavelet coefficients was used to regularize the registration problem. This regularization led to sparse transformations with respect to the wavelet basis and thus facilitated their storage in memory. 

5) Locally Affine Models: Locally affine models parametrize the transformation by locally linear deformations. One may discern two different cases: 1) piecewise affine models, and 2) poly-affine ones. In the first case, the image is mosaicked by a set of triangles or tetrahedra whose nodes parametrize the deformation. Inside each region, affine interpolation takes place. Efficiency and invertibility are the main strengths of this method, while lack of smoothness in the region boundaries is its main limitation. In the second case, fuzzy regions are used in order to tackle the aforementioned drawback and produce a smooth transformation. 

a) Piecewise Affine Models: Some of the most recent approaches using a piecewise affine model include, but are not limited to, the following. Hellier et al. [161] proposed a multi-resolution and multi-grid approach. The image was partitioned adaptively into cubes and an affine transformation was inferred for each one. A regularization energy term encouraged neighboring pairs to deform similarly. In a similar fashion, Zhang et al. [162] tackled diffusion tensor registration by taking into consideration tensor reorientation. The images were separated into contiguous blocks and an affine transformation was recovered for each one of them. Regularization on the interface of regions ensured the global smoothness of the transformation. 

Pitiot et al. [163] reconstructed volumes of histological images by employing a piecewise affine transformation model. The images were separated into independent components through hierarchical clustering. In a subsequent step, affine registration was performed for each pair of regions. The final transformation was estimated by calculating the affine transformation for each region and applying a nonlinear interpolation in between the regions. Commowick et al. presented similar approach was presented in [164]. The main difference between the two methods lies in the fact that a regularization step followed to improve the smoothness in the interpolated areas. The regularization was based on the Log-Euclidean framework using Euclidean differences between the logarithms of the affine transformations. 

Two more recent applications of piecewise affine models were presented in [165], [166]. Cootes et al. [165] favored the use of piecewise affine transformations as they can be easily inverted. Buerger et al. [166] proposed a hierarchical framework to adaptively separate the images into regions. Splitting was formulated as an energy minimization problem and three criteria were used. The first criterion tried to group regions with rich structural information. The second criterion grouped regions with significant residual error in large blocks, while the last criterion encouraged regions with similar motion to be considered together. The second was found to perform best. 

Most approaches that employ piecewise linear strategies consider the affine transformations independently. As a result, singularities may occur and the transformation is not globally invertible. To account for this drawback, sophisticated methods have been introduced. Narayanan et al. proposed a transformation model that is affine at the center of a region and reduces to identity as the distance from the center increases [167]. This novel transformation model has a closed form and can be computed efficiently. Moreover, constraints were given in the form of bounds on the translation so that invertibility is ensured. 

b) Poly-Affine Models: Arsigny et al. [168] presented a poly-rigid/affine transformation model. the transformation is parametrized by a set of anchor points $a _ { i } ,$ a parameter $p _ { i }$ that defines the importance of every point and a distance $\sigma _ { i } .$ . Fuzzy regions are defined by calculating the influence of an anchor point at each position of the image as $p _ { i } * G _ { a _ { i } , \sigma _ { i } } ( \mathbf { x } ) , G _ { a _ { i } , \sigma _ { i } }$ denotes a Gaussian function parametrized by a mean value $a _ { i }$ and a standard deviation $\sigma _ { i } .$ . Given the transformation of the set of anchor points, the global transformation at each point is given by a distance-weighted sum of infinitesimal velocities at the known points, integrated over time. No closed form exists and a computationally expensive integration of ODEs is necessary. Arsigny et al. [169] extended the poly-affine October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

transformation so that its inverse is also poly-affine. Moreover, the fusion of affine transformations was rendered invariant to affine changes of the coordinate system. 

## C. Knowledge-Based Geometric Transformations

In medical image analysis, there are registration scenarios that involve a specific well-defined task. More specifically, registration is either performed between any image and a specific target image or involves image acquisitions of specific anatomical organs. In these cases, it is possible to introduce knowledge about the deformations one tries to recover. 

Introducing knowledge regarding the deformation may be achieved in two ways. In the case that the target domain is fixed in registration because it exhibits desired properties (e.g., it is manually annotated), one can learn a high dimensional statistical model of deformations by performing pairwise registrations between the target image and the data that one has at their disposition. Subsequently, when a new image is to be registered to the target image, the learned model can be used to penalize configurations that diverge from it. The second method consists of exploiting our knowledge about the deformability of the tissues and constructing biomechanical/biophysical deformation models that mimic their properties. 

The main motivation behind creating more informed priors is to render the registration method more robust and stable. A registration method is characterized as robust, when its performance does not drastically degrade for small deviations of the input images from the nominal assumptions. In other words, the presence of a small fraction of artifacts or outliers results in small changes in the result. Robustness is, for example, important when encountering images of pathology (e.g., images characterized by the presence of tumors that can be regarded as outliers). A registration method is characterized as stable, when small changes in the input data result in small changes in the result. The stability of the method is, for example, important in longitudinal studies when temporal smoothness, or stable results, can be associated to normality and differences are attributed to temporal anatomical changes. On the other hand, the quality of the solution is conditioned on the quality of the learned model. Learning a high dimensional model is a challenging task that is further impeded by the limited number of training samples. 

1) Statistically-Constrained Geometric Transformations: Statistical deformation models (SDMs) capture statistical information about deformation fields across a population of subjects. These methods are able to reduce the number of degrees of freedom, and consequently the computational demands of the problem, while achieving robust performance. Nonetheless, the use of SDMs implies important assumptions. First, one should be able to train the high dimensional statistical model from an often limited number of subjects. Second, it is assumed that the set of images used during the learning step is representative of the population that will be analyzed. Hence, a statistically-constrained registration framework is limited by previously-observed deformations. Subsequent refinement by conventional registration has been proposed to cope with this limitation. 

Statistical models of variability have been applied successfully to many problems in medical image analysis. One of the most prominent examples concerns statistical models of shape variability applied to segmentation [170]. Cootes et al. [170] studied shape variability by performing principal component analysis (PCA) on point correspondences. Wang and Staib [35] combined a statistical shape model over boundary points and a physics-based regularization term in a Bayesian approach to solve the atlas-based registration problem. 

PCA has also been applied in the case of dense deformation fields to derive priors that can be used to constrain registration. Gee and Bajcsy [17] described a recursive way to update the model given new observations while accounting for the limited number of samples. Wouters et al. [171] used PCA to model the deformation and registration was performed by adjusting the coefficients of the principal components while maximizing mutual information (MI). 

Tang et al. [172] also used PCA to learn an SDM to accelerate image alignment. Once the model was learned, the authors created a set of intermediate target images by sampling along each dimension of the estimated multidimensional Gaussian distribution. The registration of a new image was performed by projecting it to the intermediate target image that is closest in intensity similarity, and by refining the result with a conventional registration method. In a similar approach, Kim et al. [173] used support vector regression models to predict the intermediate target image. The regression models had learned the correlations between deformations and image appearances. 

Rueckert et al. [174] performed statistical analysis on the displacement ofthe control points ofthe FFD grid that deforms the image. Loeckx et al. [175] used a similar model to tackle lung radiograph registration. The statistical model was augmented by incorporating translation and scaling, to account for the fact that the training set was created by manual alignment of image pairs without prior global spatial normalization. Pszczolkowski et al. demonstrated that the model in [174] can encode landmark position information [176]. 

Glocker et al. [177] also proposed a model that captures variations in the displacements of the control points of the FFD grid. In the first place, a clustering step was performed to reveal the co-dependencies between node displacements. Then, Gaussian mixture models were used to represent the probability density function (PDF) of the relative displacement of two cluster centers and thus capture information about the global nature of the desired deformations. Similarly, PDFs were learned over the relative displacements of the cluster and its cluster members capturing the local information of the desired deformations. The learned priors were introduced as soft constraints in a discrete Markov Random Field registration framework through the consideration of appropriate pairwise interactions. 

Xue et al. [178] tackled the problem oftraining a high dimensional SDM from a limited number of samples by employing wavelet-based decompositions and estimating the PDF of each band by applying PCA to each one. Two SDMs were trained, one captured variations about the deformation fields while the second encoded information about the Jacobian determinant of the deformation fields. The registration result was constrained by the these models as well as a nested Markov random field (MRF) regularization scheme. In a subsequent work, Xue and Shen [179] proposed the use of conventional registration to refine the result of the statistically-constrained method. 

Pennec et al. [23] presented a statistical framework for nonlinear registration that takes into account the means and the covariances of the deformation tensors by computing their Mahalanobis distance. Brun et al. [180] further developed this framework by computing statistical priors on both the deformation tensors and the displacement vector fields in a nonconservative Lagrangian fluid registration algorithm. In both approaches, statistical priors were used to guide registration, instead of constraining it to follow the learned distribution. 

Lester et al. [181] presented a modified version of the viscous fluid registration algorithm that incorporated tissue information by letting the viscosity vary according to the tissue. In a similar context, Commowick et al. [182] proposed to introduce prior knowledge regarding the stiffness of the deformability of different structures by weighting an elastic-type regularization term by a space-varying scalar or tensor field. The computation of the scalar map of deformability was based on the mean of the absolute value of the logarithm of the determinant of the Jacobian while the stiffness tensor map was based on the mean of the absolute value of the logarithm of the deformation tensor. 

Yeo et al. [183] presented a conceptually complementary approach. Instead of learning the set of admissible deformations, the weights for a weighted SSD similarity criterion were inferred by optimizing the cross-validation error of a specific task. One could argue that estimating these weights is implicitly equivalent to estimating a stiffness map. 

2) Geometric Transformations Inspired by Biomechanical/ Biophysical Models: Biomechanical/Biophysical models are also inspired by physical properties. Their difference with respect to the models presented in Section II-A is that they relate closely to anatomy and physiology. Usually, finite element methods (FEMs) are employed to model the biomechanical/biophysical properties of the tissues under consideration. 

The main motivation behind using the methods of this category is the surmise that more informed priors regarding the biomechanical properties of the tissues will allow the reliable estimation of complex deformation fields with the use of few degrees of freedom. What is more, the limited search space results in improved efficiency when compared to the standard approaches. Moreover, one assumes that by creating models of deforming organs that are consistent to their physical properties, the plausibility of the estimated deformation will improve and registration will be able to better cope with challenges due to the presence of outliers or large deformations. These models are more suitable for intra-individual registration since the biophysical model is no longer valid in inter-individual settings. Nonetheless, one may advocate in favor of their use in inter-individual settings on the basis that, depending on the application, it may be meaningful to let an anatomical structure behave realistically. 

On the downside, when opting for models that aim to faithfully represent anatomical structures, one needs to accurately define the material properties as well as the necessary geometry and boundary conditions. This is a challenging procedure that is emphasized by our limited understanding of the material properties. As a consequence, the choice of the parameter values is approximately determined, while at the same time is general and not case-specific. The definition of the geometry requires an accurate segmentation of anatomical structures as well as appropriately meshing the image domain. Suitable boundary conditions can be specified by providing displacement constraints for the segmented organ surfaces. Uncertainty in the specification of these parameters may lead to undesirable bias. 

a) Tumor Growth Models: Registration between normal atlas and pathological brain images in the presence of tumors is a problem that may profit from the existence of brain-tumor interaction models [184]–[187]. One approach to tackle such cases is to correct for the topological difference between the pair of images by accounting for the tumor and its effects in neighboring structures in the normal subject. 

Kyriacou et al. [188] used a simple uniform expansion model for the tumor. The authors simulated a tumor-free anatomy that was subsequently used in a normal-to-normal atlas registration. The tumor influence was taken into account in order to produce the final deformation field. Cuadra et al. used a radial expansion model of the lesion in two cases [189], [190]. In the first case [189], the authors combined the model of lesion growth with the Demons registration algorithm [38]. In the second case [190], they used a variational method based on mutual information [191]. Ganser et al. also employed a simple radial growth model in order to perform registration between the Talairach atlas and a subject [192]. The matching process was driven by establishing point correspondences between segmented structures and the atlas. An RBF deformation model was used to estimate the dense deformation field. Nowinski and Belov [193] refined the result ofa Talairach landmark registration by assuming a radial mass-effect tumor model. 

Richer models have also been considered. Clatz et al. [184] refined the result of an affine registration between a normal atlas and a patient’s image by using a coupled model that predicts the anisotropic evolution of the tumor as well as its mass-effect. Methods that combine sophisticated brain–tumor interaction with deformable registration have been proposed in [194]–[197]. Mohamed et al. [194] trained a statistical model of the tumor-induced deformation based on a great number of tumor model simulations. This model was used to estimate the mass-effect in the atlas domain before applying deformable registration. Zacharaki et al. [195], [196] also trained a statistical model based on simulations of the tumor effect [185]. The parameters of the learned model were inferred through optimization that considered both deformation field information and image similarity. Gooya et al. [197] addressed the registration between a normal subject and a subject with Glioblastoma multiforme brain tumors. The tumor was modeled by [186]. An expectation-maximization setting was used to jointly estimate the parameters of the model and the warping. 

b) Biomechanical Models ofthe Breast: Another field for application of biomechanical models is breast imaging. Biomechanical modeling is important in tackling large deformations which are typical in breast imaging applications such as imageguided interventions [198], cancer diagnosis [199] and surgical planning [200]. The ability of FEMs to realistically simulate October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

breast deformations has led to their use for the validation ofregistration methods [201]–[203]. 

There are two main causes of breast deformation, gravity and plate compression. When patients are imaged under different positions (typically prone-supine), the breast is deformed greatly under the influence of gravity. FEMs have been used either to register the images [200], [204] or to provide a more appropriate initialization for standard intensity-based nonrigid registration methods [205]–[207]. 

The breast is typically compressed in mammography under the pressure oftwo plates in order to flatten and spread the tissue. As a consequence, alignment between 2D mammograms and images from other, (typically 3D), modalities is a challenging problem. FEMs have been used to tackle this problem [198], [208]–[212]. While these methods aim to align different images, they do not opt to optimize an image-similarity criterion. Instead, alignment is determined by the modeling assumptions and boundary conditions. Image driven approaches have been proposed toward estimating subject-specific tissue properties [213]–[215]. 

c) Biomechanical Models ofthe Prostate: Biomechanical models have also been used to model the prostate and its surrounding organs with applications in preoperative-intraoperative image registration problems [216] and treatment planning [217]. Mohamed et al. [218] and Hu et al. used a biomechanical model of the prostate to simulate training data to learn a statistical model that was subsequently used to constrain the registration. Alterovitz et al. [219] presented a 2D biomechanical model whose material properties and external forces were optimized by maximizing the overlap between the segmented prostate in both images. Crouch et al. [220] used medial shape models to facilitate meshing and boundary condition calculation. 

d) Miscellaneous: Biomechanical models span a great range of applications. Detailing them all here is both out of scope and impossible. Nonetheless, let us note that they have been applied in the estimation of: cardiac movement [221]–[226], brain shift during surgical operations [227] and lung movement [228], [229]. 

## D. Task-Specific Constraints

According to Hadamard’s definition of well-posed problems [11], unregularized optimization of similarity measures for high-dimensional deformable transformation models is, in general, an ill-posed problem. In order to cope with the difficulty associated with the ill-posedness of the problem, regularization is necessary. Moreover, regularization allows us to introduce any prior knowledge we may have regarding the physical properties of the underlying anatomical structure and helps optimization avoid local minima. 

There are two possible ways to regularize the problem: implicitly and explicitly. Implicit regularization may be achieved by parameterizing the deformation field with smooth functions. Explicit regularization may be achieved through the use of either hard constraints or soft constraints. Hard constraints are the constraints that the solution must satisfy in order for the registration to be successful. Soft constraints are introduced as additional terms in the energy function that penalize nonregular configurations. Soft constraints encode our preference regarding specific configurations, but deviations from the preferred configurations are allowed if driven by the other term(s) of the energy function. Physics-based deformation models are typical examples ofexplicit regularization. Moreover, explicit regularization may be used to achieve specific goals that are tailored to the problem at hand. Such goals include (see Fig. 1): 1) topology preservation, 2) volume preservation, and 3) rigidity constraints. Task-specific constraints can be, and often are, used in conjunction with physics-based models (Section II-A) and interpolation-based models (Section II-B). 

1) Topology Preservation: One of the most important properties that a registration algorithm should exhibit is the preservation of topology. The preservation of topology is equivalent to the invertibility of the deformation field. The Jacobian of the deformation field is very informative regarding the local properties of the deformation field. In order to avoid singularities in the deformation field, Christensen et al. [30] proposed to track the values of the Jacobian. When its value dropped below a threshold, an intermediate deformed image was created and the registration process was reinitialized. 

Another way to enforce the preservation of topology is through the use of constraints, i.e., by including in the objective function an appropriate term that acts upon the Jacobian. Christensen and Johnson [19] added to the objective function a term that penalizes small and large Jacobian values for both the forward and backward transformation. Similarly, Rueckert et al. [138] introduced a term in the objective function that penalizes values of the Jacobian determinant that are close to zero. 

A different strategy is to formulate registration as a inequality constraint optimization problem. Musse et al. derived linear inequality constraints so that the topology is preserved [157]. The optimization was solved by employing a fast method that bears a resemblance to sequential linear programming. Noblet et al. extended the previous framework in the case [158]. The authors optimized the energy under the constraint that the Jacobian will stay between user specified bounds. Interval analysis techniques were used in order to solve the optimization problem. Haber and Modersitzki [230] also used inequality constraints. They used a variant of a log-barrier method to solve the optimization problem. Instead of solving the initial constrained problem, a sequence of unconstrained ones was employed. The weight for the barrier terms increased gradually for each unconstrained problem that was optimized by applying a variant of the Gauss-Newton’s method. 

Sdika [137] also proposed a constrained optimization framework to ensure that the transformation is invertible. Two constraints were investigated for the case ofa transformation model parametrized by cubic -splines. The first constrained the Jacobian ofevery pixel to be greater than a threshold. This constraint did not control the value of the Jacobian between the voxels. To account for that, the author proposed a second constraint that relates the Jacobian with its derivative. In that way, the Jacobian was restricted to be within a range of values. Moreover, its derivatives were constrained to be close to zero when approaching values close to the bounds. Chun and Fessler devised a simpler penalty for the case of -splines [231]. The penalty October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

takes into account the difference between two adjacent nodes and is memory efficient. 

2) Volume Preservation: In many applications, volume preservation is also important. Such a constraint is of particular interest when we know that the imaged anatomical structure is not compressible and that all changes are due to either motion or intensity changes provoked by the action of a contrast agent. A simple example is a rigid part of the body such as a bone structure. More complicated cases include deformable structures that preserve their volume such as breast, myocardium and liver. 

Tanner et al. [232] proposed a sequential approach for volume preserving deformable registration using an FFD model. First, a standard registration was performed. Based on its result, the areas whose volume should be preserved were identified. Then, the control points of the FFD that influenced these areas were grouped and restricted to move by a constant displacement that is equal to the mean value of their displacements during the initial registration step. Finally, the registration was solved again for the rest of the variables. Greene et al. also presented a sequential approach for image-guided adaptive radiotherapy using an FFD model [233]. First, the organs of interest and the bones were segmented and independently registered. Then, a constrained framework was used to estimate the FFD transformation that maps from one image to another. The displacements of the control points that influence the segmented objects were constrained to be close to the displacements that were calculated during the individual object registrations. 

Rohlfing et al. employed a volume preserving strategy to register contrast-enhanced MR breast images [234]. The objective function comprised an image matching term and a term that penalized volume changes. The penalty integrated the absolute logarithm of the Jacobian determinant and was zero only when local volume was preserved. Haber and Modersitzki [235] presented a constrained optimization approach for volume preservation. The proposed energy function, consisting of a matching and regularization term, was minimized under the constraint that the determinant of the transformation is equal to one $\nabla \mathbf { u } ) - 1 = 0 )$ 

The myocardium is known to be a nearly incompressible material. Therefore, applications involving the deformation of the myocardium may profit from including an incompressibility constraint. Bistoquet et al. [236] approximated the previous constraint with $\nabla \cdot \mathbf { u } = 0$ . This constraint was enforced by the use of divergence-free radial basis functions as deformation model [128]. In addition, a hard constraint was introduced in the objective function to penalize deviations from incompressibility. Dauguet et al. [237] constrained the determinant of the Jacobian to be close to one in a predefined region by using Lagrange multipliers. Mansi et al. took a different approach in [50]. They constrained the velocity field to be divergence-free. This method was based on the fact that the integration over time of divergence-free velocities results in incompressible deformations. 

3) Rigidity Constraints: The presence of rigid anatomical structures in medical images motivates the incorporation of rigidity constraints in image registration. Loeckx et al. [238] locally constrained a nonrigid FFD registration method by penalizing deviations of the Jacobian from orthogonality. Staring et al. [239] imposed rigidity by introducing three conditions. The first condition required the second derivatives of the transformation to be zero. The second condition forced the orthonormality of the rotation matrix, while the third condition required the determinant of the Jacobian to be equal to one. Modersitzki [240] has also investigated local rigidity in a variational setting. Modersitzki introduced a third term in an objective function comprising a matching and a regularization term. The additional term controlled the rigidity of the transformation by forcing its Jacobian to be linear, orthogonal and orientation preserving. 

## III. MATCHING CRITERIA

We can distinguish three groups of registration methods according to how they exploit the available information to drive the matching process (see Fig. 2). 

On one hand, geometric methods opt for the establishment of correspondences between landmarks. The landmarks are assumed to be placed in salient image locations which are considered to correspond to meaningful anatomical locations. The underlying assumption is that saliency in the image level is equivalent to anatomical regions of interest. Geometric registration is robust with respect to the initial conditions and the existence of large deformations. The solution of the registration problem is obtained in a relatively straightforward way once landmarks have been extracted. However, locating reliable landmarks is an open problem and an active topic of research. Most importantly, the sparse set of directly obtained correspondences gives rise to the need for extrapolation. Interpolation results in a decrease in accuracy as the distance from the landmarks increases. The interest regarding geometric methods has decreased during the past decade. Nevertheless, geometric methods constitute a reliable approach for specific applications. They are of interest when intensity information is undermined due to the presence of pathologies while geometric structures remain stable (e.g., retina registration [241]). Geometric registration has also important applications in image-guided interventions [242], [243]. 

On the other hand, iconic methods, often referred to as either voxel-based or intensity-based methods, quantify the alignment of the images by evaluating an intensity-based criterion over the whole image domain. When compared to the geometric methods, this approach has the potential to better quantify and represent the accuracy of the estimated dense deformation field. Nonetheless, it comes at the cost ofincreased computational expense. Where geometric methods use a small subset of image voxels to evaluate the matching criterion, iconic methods may use them all. Moreover, due to the fact that salient points are not explicitly taken into account by the matching criterion, the important information they contain is not fully exploited to drive the registration. In addition, initial conditions greatly influence the quality of the obtained result due to the nonconvexity of the problem. 

Hybrid methods combine both types of information in an effort to get the best of both worlds. 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/41108bf2-41de-4b78-b5a2-883a95e73ab5/8927d4e41c2266fc7d681191a45a35cfc390fcbbf718e8399d39c82a167010db.jpg)



Fig. 2. Classification of matching criteria.


## A. Geometric Methods

Geometric methods aim to register two images by minimizing a criterion that takes into account landmark information. Before describing any methods, let us introduce the known and unknown variables of the problem. 

The known variables consist of two sets of landmarks $( K =$ $\left\{ \kappa _ { 1 } , \ldots , \kappa _ { n } \right\}$ and $\Lambda = \{ \lambda _ { 1 } , . . . , \lambda _ { m } \} )$ ). These sets of landmarks can be created using a key-point detector strategy. The first set of landmarks contains points belonging to the source domain $\Omega _ { S }$ , while the second contains points that belong to the target one $\Omega _ { T }$ . The set of unknown variables comprises: 1) the correspondence, and 2) the transformation. 

Three classes ofmethods can be separated based on which unknown variable is estimated [244] (see also Fig. 2): 1) methods that infer only the correspondence, 2) methods that infer only the spatial transformation, and 3) methods that infer both variables. Let us emphasize that these are not the different components of geometric methods. Indeed, methods that infer only the correspondence can be used in conjunction with an interpolation to establish dense correspondences between two images. Nonetheless, these are different methods that exploit geometric information in order to solve distinct problems. 

In the remainder of this section, we are going to first give a brief presentation of strategies for detecting point of interests. Then, we are going to continue with the presentation of methods based on the previous classification. In this section, we interchangeably use the terms landmarks, points of interest and key-points. 

1) Detecting Points ofInterest: The first step in geometric registration is to detect points of interest. Images that contain sufficient details facilitate point detection. Medical images are not as rich in details as natural images [4]. That is why, point detection has mainly drawn the interest of the computer vision community. Landmark extraction has been studied more in the case of images and less in the case of images. Before continuing, let us refer the interested reader to a recent book by Goshtasby [10] where point-detectors and descriptors are more extensively studied. 

The detection and the matching of points of interest are inherently coupled with the way the landmarks are described. The richness of the description is important in order to detect salient points and better disambiguate between close potential candidates during matching. Moreover, as the imaged objects undergo deformations, the appearance ofthe points ofinterest will vary between images. Therefore, descriptors should be invariant to such changes in order to allow robust detection and matching under deformations. 

A detailed overview of the point detectors that have been proposed in the computer vision literature is out of the scope of this review. Nonetheless, let us give a brief description of some important key-point detector methods. Harris et al. proposed to identify corners by exploiting the information conveyed by the structure tensor [245]. Specifically, points of interest are determined by considering the following quantity: det $( A ) - \alpha \mathrm { T r } ( A ) ^ { 2 }$ . In similar lines, Shi and Tomasi [246] proposed to use the minimal eigenvalue of the structure tensor in order to track points of interest. 

Many extensions to the Harris detector have been proposed in the literature. Their main aim was to impose a certain invariance. One may cite the approach proposed by Triggs [247] and affine-invariant Harris and Hessian [248]. Affine October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

invariance is important as it enables the detection of points under affine transformations and a lot of efforts have been concentrated in defining such detectors. An evaluation study comparing the most important affine invariant detectors was presented by Mikolajczyk et al. [249]. For review of point detection methods, the interested reader is referred to the works of Schmid et al. [250] and Triggs [247]. Evaluation studies of point and corner detectors have been performed by Schmid et al. [250] and Mokhtarian and Mohanna [251]. 

An alternative way to determine point of interests is by performing scale-space analysis and detecting blob-like regions. The use of the Laplacian of Gaussian has been investigated to perform this task. The image is convolved with different scales of a Gaussian kernel and at each level the Laplacian operator is applied. Lindeberg proposed to track across scales the local maxima/minima of the response of the Laplacian operator in order to detect key-points [252]. Kadir and Brady [253] proposed a multiscale approach for the detection of salient regions. The algorithm was based on the use of local entropy to quantify saliency. Matas et al. proposed a technique for blob detection [254]. A multiscale representation of image regions was created by thresholding for different values in the intensity domain. These regions were tracked and selected based on their area’s stability to change of the threshold value. 

Lowe [255] proposed to use the Difference ofGaussians, that is an approximation of the Laplacian, to create a scale-space representation. Feature points were detected by extracting the local minima/maxima ofthe this scale-space representation. The local Hessian information was used to reject spurious points. Lowe’s scale invariant feature transform (SIFT) algorithm to describe key-points was based on the gradient information at the scale a point of interest was detected. For every pixel in a neighborhood ofthe key-point the gradient magnitude was computed. Its value was weighted depending on its distance from the key-point. From these values, gradient orientation histograms were computed and normalized to account for photometric variations. Many variants of SIFT have been proposed. 

Ke and Sukthankar proposed PCA-SIFT [256] where the gradient image of the local patch is projected to lower dimensional space constructed by principal component analysis (PCA). Mikolajczyk and Schmid proposed the use of gradient location and orientation histogram (GLOH) [257]. The authors proposed to use a log-polar pattern for the spatial sampling and PCA to decrease the dimensionality of the descriptor. Bay et al. [258] proposed the speeded-up robust features (SURF) that are based on the application of the Haar wavelet in the region of the point of the interest. Morel and Guoshen proposed an affine invariant version of SIFT [259]. Invariance was introduced by simulating the latitude and longitude angles. 

For a comparison between the original SIFT and its variants see [260]. For a comparison ofthe performance ofdifferent feature descriptors, the interested reader is referred to [257], [261]. 

The development of such generic approaches to extract points of interest is less investigated in medical image analysis. Nonetheless, a number of extensions of SIFT in higher dimensions have been proposed. Cheung and Hamarneh extended SIFT in the domain [262] and reported results for the and case. Ni et al. also presented an extension of SIFT to the image domain [263]. These approaches ignored the tilt-orientation information. Allaire et al. [264] proposed another extension of SIFT in the domain that is fully orientation invariant. The authors proposed to create an additional histogram to determine the tilt angle. Flitton et al. [265] proposed the use of a tilt histogram for the full definition of the orientation when extending SIFT in the domain. 

Cheung and Hamarneh [262] validated their extension of SIFT by matching landmarks between MR images and $3 D + t \mathrm { C T }$ images. Ni et al. used SIFT to ultrasound volume stitching toward panorama creation [263]. Allaire et al. used SIFT to register planning CT data to cone bean CT data [264]. Niemeijer et al. used matched SIFT points in order to tackle rigid registration between optical coherence tomography (OCT) images [266]. Han extended the SURF descriptor [258] to and used it in a hybrid registration framework [267]. Yang et al. used salient the scale invariant features [253] to tackle geometric registration that infers both the correspondence and the spatial transformation [268]. Toews and Wells used scale invariant features for rigid model-to-image registration [269]. We are going to discuss in more detail these methods in the section that is more related to each one of them. 

To the best of our knowledge, feature detection in medical image analysis is performed in a task specific manner, usually as product of a segmentation preprocessing step. Pennec et al. extracted points and lines in surfaces through the use ofdifferential geometry for rigid brain registration [270]. In brain image registration, sulci information has been used in [89], [271]–[273]. The cortical surface information has also served as feature in [273]–[275]. 

Retina image registration is another application where extracting geometric cues has been investigated. The intensities in the nonvascular part of the image are homogeneous, while important information is conveyed by the vasculature. Can et al. used the branching and crossover points of the blood vessel structure as feature points [276]. Stewart et al. additionally used the centerlines of the segmented vasculature [241]. For each centerline point, its location, tangent direction and width were retained. Vascular structures are also important in brain sift correction [277], pulmonary CT images [278] and liver registration [279]. That is why a number of task-tailored detectors have been devised [280]–[283]. 

Lastly, fiducial markers are also used to guide image registration. Some resent studies regarding the errors in the process are given in [284]–[286]. 

2) Methods That Infer Only the Correspondences: Methods that belong to this class aim to solve only the correspondence problem. In other words, these methods aim to assign every point $\kappa _ { i } \in K$ to its corresponding point $\lambda _ { j } \in \Lambda$ . Establishing solely correspondences can be useful when they are used in combination with an interpolation-based transformation model to estimate dense displacements between the two images. Hybrid registration (see Section III-C) is another case where such methods are of interest. One uses the sparse geometric correspondences along with an iconic criterion to improve the estimation of the spatial transformation. 

Having established a discriminative and ideally deformation invariant description ofthe key-points, correspondences may be October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

established either by 1) relying solely on the closeness of the descriptions, or 2) by incorporating structural constraints. For a different classification as well as the presentation ofsome earlier works in the field, the interested reader is referred to [244]. 

a) Matching by Descriptor Distance: In the first case, the information contained by the descriptor is used to determine the correspondences. There is an implicit assumption that the descriptors are constructed so that the use of the Euclidean distance is sufficient to rank potential matches. This construction can be achieved by appropriate rescaling of the feature vector values. Based on an established ranking, different matching strategies may be considered. 

The simplest strategy is thresholding; points that exhibit a similarity higher than a threshold are matched. The definition of the threshold can be achieved by studying the receiver operating characteristic (ROC) curve. A different strategy is to assign each point to its closest candidate. Closeness is defined based on the Euclidean distance in the descriptor space. As the probability of detecting a false positive is significant, a threshold is still needed to control it. The third strategy is to take into account the ratio between the distance with the nearest and the second nearest neighbor in the feature space. For an evaluation of these strategies, the interested reader is referred to [257]. A fourth strategy consists of verifying the uniqueness of the matching by evaluating the third criterion in both the forward and backward direction [262], [266], [267]. A point is matched to if and only if is the best match for , and is the best match for . 

While being intuitive and efficient, these matching approaches discard any information regarding the spatial location of the key-points in the image. The incorporation of such knowledge aims to better constrain the matching problem and further reduce the number of erroneous correspondences. 

b) Matching Through Geometric Constraints: A popular way to introduce structural constraints is by formulating the problem as graph matching. Leordeanu and Hebert [287] proposed a spectral technique to solve the matching problem. Pairwise constraints were used to preserve pairwise geometry. Berg et al. [288] formulated the problem of recovering feature correspondences as an integer quadratic programming problem. Changes in the length and the direction of vectors defined by pairs of features were penalized. Torresani et al. also employed pairwise constraints to model local spatial coherence [289]. Moreover, the authors showed that is possible to handle outliers during the optimization. 

Despite the success pairwise constraints have had in many applications, they are limited with respect to the relations they can model. Recently, a number of researchers have tried to tackle the graph matching problem with higher order constraints. Duchenne et al. [290] generalized the spectral matching method [287] to higher order constraints. A tensor power iteration method was employed to solve the matching problem. Zass and Shashua in [291] proposed a similar formulation, while using a different optimization method. Wang et al. [292] proposed a higher-order graph matching formulation that incorporates learned structural constraints in a segmentation framework. The inference was performed by a dual decomposition based method [293]. 

3) Methods That Infer Only the Spatial Transformation: The aim of these methods is to estimate the spatial transformation that, when applied, will align the two sets of landmarks and . These methods do not aim to explicitly establish correspondences between the two landmark sets. The output of the algorithm is the spatial transformation that relates the two point sets and not an explicit assignment of the every point $\kappa _ { i } \in K$ to a point $\lambda _ { j } \in \Lambda$ 

Two different classes of methods can be distinguished according to whether the correspondences are known or not. The case of known correspondences is briefly presented for completeness reasons. We focus more on the case of unknown correspondences because it is more challenging and there is a number of recent algorithms that have been proposed to tackle the problem. 

a) Known Correspondences: Two categories of methods should be considered (see Fig. 2). The first one assumes that the correspondences are known in an exact or inexact way. This problem is known as exact or inexact landmark matching. In the exact case, a smooth transformation is sought so that the correspondences are respected exactly or a regularization energy is optimized under correspondence constraints. In the inexact case, a compromise between matching and smoothing the deformation is preferred. 

Procrustes analysis is a popular method for shape analysis and is useful when homologies between point-sets are given [165], [294]–[296]. In Procrustes analysis, a least-squares distance is minimized. Given the correspondences, a solution that consists oftranslating, rotating and scaling can be analytically calculated [295]. 

Given the correspondences, one may estimate nonrigid transformations by adopting an interpolation strategy (Section II-B). Radial basis functions are able to produce dense deformation fields for any spatial distribution of points. Moreover, approximating splines are able to account for the uncertainty in the estimated correspondences [110], [131]. Guo et al. has presented a solution for both the exact and inexact landmark matching problems for the case of diffeomorphic deformations [297]. Glaunes et al. have extended this method to the case where the domain is a sphere [82]. 

b) Unknown Correspondences: The second subclass opts to estimate the transformation without concerning itselfwith the establishment of correspondences. These methods are more robust to missing correspondences and outliers. One may distinguish two different subclasses depending on the nature of the transformation that is estimated. The methods that belong in the first category estimate a global linear transformation, while the methods in the second category estimate a nonrigid transformation. For the description of some of the methods that belong to the first class, we refer the reader to [244]. Because the aim of this review is to describe the recent advances in deformable registration, we are going to focus here on the second class of methods. 

The estimation of nonrigid transformations was achieved through the use of alternative representations of the geometric information. One possibility is to represent the point sets as probability distributions. In this case, the nonrigid transformation is estimated by minimizing a distance measure between the two distributions. Glaunes et al. [84] extended the large diffeomorphic deformation framework in the case of distributions and unlabeled point sets. Point sets were modeled as a weighted sum of Dirac measures and a kernel-based error measure was used. Tsin and Kanade [298] proposed to register point sets based on a measure called kernel correlation. The proposed measure is proportional to the correlation of two kernel density estimates. Singh et al. presented a similar approach based on kernel density correlation [299]. 

Gaussian mixture models (GMMs) are a common way to model distributions. Jian et al. [300] modeled each point set using GMMs and used a $L _ { 2 }$ distance to compare them. Myronenko and Song [301] recast registration as a probability density estimation problem. The points of the first set were considered as the centroids of the GMMs which were fitted to the data (or points of the second set) by likelihood maximization. Special care was taken so that the centroids move in a coherent way. Roy et al. [302] modeled each feature of each shape as GMM. A mixture model was used to represent the shape by assuming that features are independent and identically distributed. A closed-form distance between the two distributions was used. Wang et al. used a similar model to tackle the problem of the simultaneous registration of multiple point sets [303]. Jensen-Shannon divergence was used as the similarity metric. The drawback of this approach was that the problem could not be solved in closed-form. Instead, a computationally and memory demanding estimation based on the law of large numbers was required. In a subsequent work, Wang et al. [304] alleviated this shortcoming by using the generalized -divergence that allows for a closed-form solution. Tustison et al. also used a GMM with the difference that the Gaussians were not isotropic [305]. The Havrda–Charvat–Tsallis (HCT) divergence was used to compare the two distributions. 

Another way to perform nonrigid registration of shapes and points without caring to establish correspondences is by adopting a representation of the geometric information based on the use of signed distance functions. In this case, the geometric primitives (e.g., landmarks or shapes) are assigned to zero distance, while the rest of the image elements are assigned a signed value based on their euclidean distance from the geometric primitives. Based on this representation, the optimal transformation can be estimated by performing standard intensity-based registration. 

Paragios et al. embedded shapes to the higher dimensional space defined by the signed distance transform and register them by evaluating the sum of squared differences criterion over a narrow band around the shapes [306]. Huang et al. used the same shape representation and investigated the use of Mutual Information to globally align them [307]. The sum of squared differences was used to nonrigidly register the shapes. Savinaud et al. represented both silhouettes and landmarks using the Euclidean distance transform [308]. Leow et al. used implicit representation to tackle brain warping [83], [85]. Leow et al. formulated the energy minimization problem as a curve evolution problem motivated by the geodesic active contours [309]. 

4) Methods That Infer Both the Correspondences and the Transformation: The last class of methods aims to estimate the correspondences and the transformation at the same time. This is usually performed in an iterative way. First, one component is estimated, and then the other component is refined based on this estimation. 

One of the most well-known approaches is the iterative closest point (ICP) method proposed by Besl and McKay [310]. Simplicity and speed are the main characteristics of this method. Correspondences are defined based on a closest (in a geometric sense) neighbor principle. Based on this estimation, the transformation is calculated. Then, a new closest neighbor is assigned to each key-point and the process continues until convergence. ICP has drawn a lot of attention and a number of researchers have tried to improve the method over the years. Rusinkiewicz and Levoy reviewed different variants of ICP [311]. Liu has reported an overview of the improvements over ICP [312]. Pottmann et al. presented a study of the convergence properties of the ICP algorithm [313]. 

Penney et al. [314] proposed to add Gaussian noise to the positions of the points in one set before each iteration of the original ICP. The magnitude of the noise was decreased as the process advanced. The motivation behind this strategy was to improve the precision and robustness of the algorithm. Granger and Pennec [315] proposed an approach named multi-scale EM-ICP. The method is similar to standard ICP with a Mahalanobis distance. The principal difference lies in the estimation of the transformation step where multiple matches weighted by Gaussian weights were considered. The problem was solved in an expectation-maximization fashion. Sharp et al. [316] investigated the use of shape features in addition to the positional information when estimating the correspondences. 

Stewart et al. [241] proposed a dual-bootstrap ICP method to register retinal images. The method operated initially on small regions where accurate correspondences could be obtained. Based on these correspondences low order transformations were estimated. In the subsequent steps, the size of the regions as well as the order of the transformation model were refined. The region refinement was based on the uncertainty of the transformation. Liu [312] used collinearity and closeness constraints in order to increase the robustness and accuracy of the algorithm for free form deformation. Estepar et al. [317] allowed for anisotropic noise in both target and source point sets in order to render the algorithm more robust. The problem was cast in the form of a Generalized Total Least Square problem. Maier-Hein et al. [318] recently proposed a related work that accounts for localization error. 

Let us note that ICP method, as well as its variants presented here, estimate a global linear transformation. An important extension to nonrigid scenarios was proposed by Chui et al. [244]. The proposed thin-plate spline robust point matching (TPS-RPM) algorithm iterates between estimating the correspondence with the softassign method and computing the transformation with a TPS model. Chui et al. [273] further refined the latter approach by iteratively solving a clustering and matching problem. 

## B. Iconic Methods

In iconic methods, the matching term integrates the evaluation of a dissimilarity criterion that takes into account the intensity information of the image elements. Devising an appropriate October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

criterion is an important and difficult task. The criterion should be able to account for the different physical principles behind the acquisition of the two images and thus for the intensity relation between them. Moreover, the properties of the similarity function (e.g., its convexity) may influence the difficulty of the inference and thus the quality of the obtained result. 

An ideal dissimilarity criterion would take low values when points belonging to the same tissue class are examined and high values when points from different tissue classes are compared. Moreover, an ideal criterion should be convex, allowing for accurate inference. There is an important balance that should be struck between the convexity and ability to distinguish between points belonging to different tissues. On the one hand, convexifying the objective function will facilitate the solution of the problem. On the other hand, it may lead to a less realistic problem because the problem is nonconvex in its nature. 

At this point, two cases should be distinguished regarding the iconic methods (see also Fig. 2): 1) the mono-modal case, involving images from one modality, and 2) the multi-modal one, involving images from multiple modalities. 

1) Mono-Modal Registration: In the mono-modal case, the same imaging device is used to capture the same type of information for both volumes. 

a) Intensity-Based Methods: Different matching criteria can be devised depending on the assumptions about the intensity relationship between the images. In the case that the same anatomical structures are assumed to correspond to similar intensity values, the sum of squared or absolute differences (SSD and SAD, respectively) can be used as a matching criterion. The choice between the two depends on the assumption regarding the noise that corrupts the image intensities. In the case that a linear relation is assumed between the signal intensities, the optimal criterion is cross correlation (CCor) and correlation coefficient (CCoef) [1], [78], [319]. 

b) Attribute-Based Methods: Intensity information may lead to ambiguous matching and local minima in the objective function when pixels of the same anatomical structure take similar intensity values [119]. A number of researchers have proposed to increase the dimensionality of the feature space in order to cope with this shortcoming. A way to augment the feature space is by introducing local information through the use of attributes that represent the geometric structure of the underlying anatomy. These approaches are referred to as feature- or attribute-based ones. These approaches focus on a different way to represent image information, while they use standard similarity measures. 

Shen and Davatzikos [119] proposed the use of an attribute vector including geometric moment invariants in an attempt to capture local anatomical information at different spatial scales. The motivation was that a rich enough attribute vector would be able to differentiate voxels that would be considered the same based only on their intensity information. Thus, fewer local minima would be present and better accuracy may be achieved. To further reduce the effect of the local minima, they proposed a hierarchical scheme that successively approximated the objective function by progressively increasing the number of voxels where the matching criterion was evaluated. 

The previous method requires a presegmentation step in order to introduce local spatial information. Xue et al. proposed the use of Daubechies wavelets to populate the attribute vector in order to remove the requirement for segmentation [320]. The attribute vector was constructed in a multiscale fashion to be translation and rotation invariant. Shen proposed to tackle the above shortcoming by using local histograms and boundary information as attributes [321]. Wu et al. [322] proposed to use a learning approach in two ways. First, the authors proposed to learn the optimal scale for the geometric features for each voxel. Second, they proposed to learn which voxels should be used to drive the registration process. They proposed to take into account the saliency and the consistency of the description of the voxels across the training data. 

Local information may also be incorporated by exploiting the local frequency representations obtained as response to Gabor filters [323], [324]. Gabor features have proven successful for both mono-modal and multi-modal image registration as they are able to capture information across different scales and orientations. Ou et al. [323] optimized the Gabor features to be more distinctive and employed the notion of mutual saliency to let the most reliable points drive the registration process. However, Liao and Chung [325] argued that frequency spectra of MRI brain images often exhibit non-Gaussian behavior and thus the choice of Gabor filters is not optimal. They proposed the use ofsymmetric alpha stable filters and showed experimentally that they outperform Gabor features in nonrigid MRI brain registration. Liao and Chung proposed a new feature for nonrigid registration in [326]. The feature is a uniform spherical region descriptor and is invariant with respect to rotation as well as monotonic gray-level transformation. Thus, it is able to account for the presence of a bias field. Myronenko and Song proposed to use residual complexity (RC) to account for complex spatially-varying intensity distortions [327]. This method attempts to register two images by minimizing the number of basis functions that are required to code the residual image. 

2) Multi-Modal Registration: Multi-modal registration is more challenging as the choice of an appropriate matching criterion is a harder task. Two main approaches have been proposed to solve the problem (see also Fig. 2): 1) use of information theoretic measures, and 2) reduction of the multi-modal problem to a mono-modal problem. The latter can be achieved by either 1) simulating one modality from another, or 2) mapping both modalities to a common domain. Here, we are going to focus primarily on information theoretic approaches as they constitute the most frequently used way to tackle the challenges posed by multi-modal registration. Reduction techniques will also be briefly discussed. 

a) Information Theoretic Approaches: Information theoretic approaches were popularized by two different groups, one in US [328], [329], and one in Belgium [330], [331]. Both teams investigated the use of mutual information (MI) in multi-modal image registration. The difference between their approaches is the way entropy is estimated. Wells et al. [328] and Viola and Wells [329] used a nonparametric estimator. Collignon et al. [330] and Maes et al. [331] used histograms instead. An important property of MI is its generality. MI does not assume any relationship between the image intensities. For a survey on 

MI-based registration methods, the interested reader is referred to the review by Pluim et al. [332]. 

The widespread use and study of MI has revealed some of its shortcomings. Primarily, it is not overlap invariant. Thus, in certain cases it may be possible for mutual information to be maximized when the images get misaligned. Studholme et al. proposed a Normalized version of mutual information (NMI) in order to remedy this shortcoming [333]. Recently, Cahill et al. elaborated upon the idea of overlap invariance and showed that neither NMI, MI, CR, CCor, nor CCoefare invariant to changes of overlap and proposed appropriate invariant versions of the previous similarity measures in [334]. 

The success of MI paved the way for the introduction of an important number of statistical criteria in image registration. Roche et al. [335] argued that the generality of mutual information can be a drawback when a reasonable hypothesis can be made regarding the relationship between the intensities. They proposed to use the correlation ratio (CR) as the appropriate similarity measure when the assumption of functional dependence between the image intensities is valid. 

Pluim et al. [336] compared the performance of a number of -information measures (including MI) in medical image registration. In the context of registration, -measures quantify the difference between the joint distribution of the intensities and the joint distribution that would arise if images were independent. The most important finding of the study was that there are -measures that were able to perform better than MI at the cost of more difficult inference. 

The idea to use divergence measures to compare joint intensity distributions has attracted significant attention and different divergence measures have been proposed for multi-modal image registration. Chung et al. [337] and Guetter et al. [338] used Kullback-Leibler divergence (KLD) to register multi-modal images. The joint intensity distribution was either learned from aligned pairs of images or by segmenting corresponding anatomical structures. Images got aligned by minimizing the divergence between the observed and estimated distributions. Liao et al. used Jensen-Shannon divergence (JSD) to compare learned distributions in [339]. JSD is symmetric, bounded and true metric. 

Another family of information theoretic approaches is built upon Renyi Entropy (RE) [340]. Let be a random variable with possible outcomes, then RE is defined as $R _ { \alpha } ( \mathbf { p } ) \ =$ $\textstyle ( 1 ) / ( 1 - \alpha ) \log ( \sum _ { i = 1 } ^ { n } p _ { i } ^ { \alpha } ) , \alpha \geq 0$ and $\alpha \neq 1 . p _ { i }$ denotes the probability of the outcome . Based on this entropy, the Jensen-Renyi divergence can be defined. It is symmetric, convex for $\alpha \in ( 0 , 1 )$ and is maximum when the distributions are degenerate. He et al. proposed its use for image registration [341]. Neemuchwala et al. [342] used a minimum spanning tree (MST) to estimate the RE. Spanning graphs were also used by Sabuncu and Ramadge [343]. Martin and Durrani introduced a generalization of KLD in [344]. The new divergence measure was based on modified Bessel functions of the second kind and allowed for an efficient recursive computation. The generalization ofKLD was shown to perform better than the standard measures of divergence. 

Most of the aforementioned approaches share a common drawback; they are based on a single pixel joint probability model. As a consequence, by changing the positions of the pixels in a random way and evaluating the statistical criterion, the same similarity is obtained [345]. This extreme case demonstrates that when spatial information is ignored, registration may fail because the matching criterion is not able to quantify the difference between the two images. Shading artifacts pose a more reasonable challenge where information theoretic measures may fail [345]. To rectify this shortcoming, local context can be introduced in the used criterion. 

One way to relax the way statistical criteria are globally taken into account consists of computing them locally, thus coping with the fact that the relation between the two image intensities is nonstationary. This approach was investigated by Hermosillo et al. [191] and Karaçali [346]. Hermossilo et al. derived the Euler-Lagrange equations for MI, CR, and CCoef based on locally estimated probability distribution functions. Karaçali followed a deterministic rationale to express the mutual information, joint entropy and the sum of marginal entropies over small spherical regions in closed form. 

Local evaluation of mutual information has also been proposed by other researchers. For instance, Studholme et al. [347] investigated the use ofRegional Mutual Information (RMI). The proposed similarity function is a linear weighted sum of local evaluations of MI and aims to reduce the error caused by local intensity changes. Sundar et al. proposed a robust way to compute MI [348]. The authors proposed to adaptively parcel late the image using octrees. The size of the octants is proportional to the homogeneity of the underlying image. These octant define the sampling strategy that is used to estimate the entropy. More samples are taken in regions where the density of octants is higher. In this case, the octree parcelation changes when objects move in the image and thus the estimation of the entropy changes. The method was applied in rigid registration. Loeckx et al. [349] proposed to condition the evaluation of MI upon the position. More recently, Zhuang et al. used locally evaluated MI in combination with standard global MI [350]. Under their approach, the local evaluation of the probability distribution function assesses pixels relatively to their distance from the FFD control points. 

An alternative way to introduce local context is by inserting spatial information. This has been mainly achieved by incorporating additional features that capture local geometric information, which results in higher order entropic measures. 

Pluim et al. [351] used the intensity image gradient as an additional cue. The proposed algorithm sought not only to maximize NMI but also intensity gradient information. This was simply achieved by multiplying NMI with a measure that takes into consideration both the intensity gradient magnitude and its orientation. This measure encourages the alignment of strong intensity gradients. 

Rueckert et al. [345] proposed to use second-order MI to encode local information by considering co-occurrences of intensities between neighboring voxels. That approach requires a -histogram to estimate the information measures. To account for the high dimension of the histogram and the curse of dimensionality, the number of bins was kept reasonably small. 

Russakoff et al. [352] proposed Regional Mutual Information that pushed forward the previous idea by taking into ac-October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

count co-occurrences between regions. Moreover, an efficient way to deal with the curse of dimensionality was presented. Assuming a high-dimensional distribution, the data points were transformed so that they were independent in each dimension. Then, the entropy was estimated by summing the distributed entropies. Bardera et al. [353] investigated NMI between blocks of image elements. The high-dimensional NMI was estimated using random lines and a reduced number of bins. Recently, a similar approach was presented by Yi and Soatto [354]. Their approach is based upon learning a dictionary of image patches. Each image patch is represented by the label of its closest dictionary element. Then, higher-order mutual information can be estimated by using this label representation while accounting for the euclidean transformation that maps the patch to the label. 

Instead of explicitly taking into account neighboring voxels, another way to consider local information is by extracting features that concisely describe regional characteristics. Holden et al. [355] employed Gaussian scale space derivatives and incorporated them as an additional information channel in a higher dimensional MI criterion. Gan et al. also employed a multi-dimensional NMI criterion [356]. The authors proposed to construct a new feature field by considering the average rate of intensity change between any two points in the images. The proposed feature, named maximum distance-gradient, is calculated for a set of special points placed in important gradient areas by finding for which point the average rate of intensity change is maximized. This feature contains information regarding the local edge content, the maximum rate of intensity change as well as the direction in which this change happens. The magnitude of the MDG vector field formed the supplementary channel, while its orientation was used as a second element in the similarity function. 

The approaches that employ a higher dimensional statistical criterion are troubled by the curse of dimensionality. There are not enough samples to accurately calculate higher dimensional statistical criteria. To be able to handle such calculations, most researchers resort to crude implementation approximations such as limiting the number of histogram bins. Nevertheless, ways to estimate high dimensional entropies have been proposed and used to perform image registration. 

Sabuncu and Ramadge [357] introduced spatial information through the construction of feature vectors. The resulting high dimensional entropy was estimated with the use of the MST estimator. Neemuchwala et al. used entropic graphs to tackle high dimensional -MI registration ofultrasound images [358]. Both approaches coped with global linear registration. Staring et al. tackled deformable registration of Cervical MRI using highdimensional MI in [359]. Features were used to describe local geometric information and a -nearest neighbor graph was used to estimate the multi-dimensional MI. 

Spatial information is not the only type of information that can be used to endow registration with increased robustness and accuracy. Assuming that a prior step of segmentation has been performed, tissue classification information may also help disambiguate between voxels that belong to different tissues but share common appearance properties. 

Studholme et al. [360] segmented regions by thresholding and labeling connected components. The labels were used as an additional image and the matching criterion took into account the difference between the entropies of each image and the joint entropy. 

Knops et al. [361] performed a -means clustering before registration. Based on this clustering, voxels that shared similar intensity profiles but belonged to different anatomical structures were mapped to different intensity bins during the construction of the histogram. The new remapped intensities along with the initial one contributed to an NMI-based similarity criterion. 

D’Agostino et al. [362] took into account voxel class probabilities in the matching criterion in order to tackle the labeled-tolabeled and intensity-to-labeled image registration. For the labeled-to-labeled case, KLD was used to compare the distribution ofthe joint classes. For the intensity-to-labeled registration, a version of MI was used with the difference that one of the features is a class probability and not intensity. 

b) Reduction to Mono-Modal Registration: An alternative way to proceed with multi-modal registration is to reduce the problem to a mono-modal one. By this reduction, one aims to simplify the problem and facilitate its solution. There are two possible ways to perform such a task. First, one can simulate one modality from another so that at the end both images come from the same modality. Second, one can map both images to a third domain where the registration will take place. 

Simulating one modality from another can be achieved by taking advantage of the available knowledge regarding the physical properties of the imaging device. In this case, the goal is to model the imaging process. An alternative way is to exploit available co-registered pairs of images. In this case, machine learning techniques can be used to capture the relation between the intensities. 

Roche et al. [363] tackled ultrasound (US) to MR rigid registration by simulating an US image from the MR one. The authors exploited MR intensities and MR gradient magnitude information in order to predict US intensities. Complex phenomena such as US signal attenuation and speckle were neglected. As a consequence, the simulated images roughly resembled actual US images. Wein et al. [364] simulated an US image in order to tackle the problem of CT-to-US rigid/affine registration. In order to simulate the US image, the authors employed a model that was based on the physical principles of ultrasound. A locally evaluated statistical criterion was used to drive the registration. 

Michel and Paragios [365] used the mixture of experts methods to learn the conditional probability of the target intensity given a source patch. The conditional probability was then used to drive a Markov Random Field to regularize the simulated image. 

In the second case, both modalities are mapped to a common space. As both modalities image the same anatomical structure, the assumption can be made that the local geometry would be helpful to establish meaningful correspondences. Thus, in principle, most methods apply filters to extract geometrical information. This information is subsequently used in a mono-modal registration setting. 

Maintz et al. [366] tackled rigid multi-modal registration by using morphological tools to create new gray-value intensity images. The proposed method applied morphological opening and closing to extract edge information and then cross-correlation to align the images. It resembles a surface registration with the difference that instead of having binary values, real ones were used. 

Droske and Rumpf [26] proposed an approach that was motivated by the mathematical morphology theory that states that an image can be characterized uniquely by the entity of its level sets. The common space was defined by mapping every point to its normalized intensity gradient. The registration was formulated in a variational framework where a morphological, contrast invariant, matching criterion was minimized under the influence ofan appropriate regularization term. Haber and Modersitzki [367] assumed that borders of anatomical structures correspond to intensity changes and thus opted to exploit intensity gradient information. An intermediate image domain was created by taking into account the normalized intensity gradient field. This field conveys purely geometric information and accounts for the fact that the gradient magnitude may vary among different modalities. The similarity function was based on the difference in angles between the normalized gradient vectors. 

Butz and Thiran [368] investigated the use of edge related information to cope with affine multi-modal registration. They used an edgeness operator that takes into account the local edge variance to map both images to a common space. Mutual information driven registration was then performed coupled with a multi-scale genetic optimization. Depending on the nature ofthe images, other operators may be applied. Penney et al. used the probability of vessel presence along with normalized cross-correlation to rigidly register MRI with ultrasound images [369]. 

Gabor filtering has also been used to map the images to a common domain because of their ability to capture local edge and texture information [370]. Liu et al. used local frequency representations to tackle rigid/affine multi-modal registration [324]. These representations are robust to edge strength and contrast differences. They were estimated by calculating the local phase gradient of the most significant Gabor filter response. Then, the integral squared error was chosen as the matching criterion. Jian et al. used local frequency maps for deformable registration [371]. The authors used the Riesz transform to estimate the local frequency information. Ou et al. used Gabor filters in deformable image registration [323]. Specifically, the responses of the filters were used to construct a rich vector descriptor. The images were aligned by minimizing a weighted sum of the vector differences. 

Andronache et al. tackled the problems related to the estimation of MI in small patches in [372]. Their strategy consisted of identifying the patches where the estimation ofMI becomes unreliable and then mapping them to a common pseudo-modality. The pseudo-modality depicted only common structures in both images and was constructed by decreasing the variance of the mapped intensities. In the intermediate domain, simpler criteria may be used to drive registration. 

Recently, Heinrich et al. [373] presented a new descriptor for multi-modal registration. The driving idea behind the new descriptor is the use of similarities between neighboring patches as features. This idea is borrowed from the image denoising literature. Once the descriptor is constructed a vector-difference can be used as a matching criterion. Wachinger et al. [374] proposed two techniques that derive from information theory and manifold learning to create the intermediate structural representation. The first one used the entropy of a patch centered around the voxel to assign a new intensity value. The second method used Laplacian Eigenmaps to embed the patches in a lower-dimensional manifold that preserves local distances. 

Lee et al. presented a supervised technique to learn the similarity measure for multi-modal image registration [375]. The approach was formulated in a discriminative setting where the goal is to optimize a similarity function so that correct correspondences are assigned high values and erroneous ones low. Support vector machine regression was employed to learn the metric. 

Bronstein et al. presented a supervised technique whose aim was to learn a similarity metric that discerns between corresponding and noncorresponding points [376]. This technique maps both modalities to a Hamming metric space where true correspondences are likely to have the same code, while wrong ones are not. The embedding was constructed by using AdaBoost. Michel et al. investigated the application ofthe previous method to the problem of deformable registration [377]. 

It should also be noted that some of the techniques that were previously presented under the information theoretic class of methods learn a similarity measure. The difference is that a generative framework is employed. Given co-registered data, the joint distribution of the intensities is learned. Then, either a maximum likelihood approach [378] or a divergence criterion [337]–[339], [343] is used to compare the estimated and learned distributions. 

## C. Hybrid Methods

Iconic and geometric registration methods each bear certain advantages while suffering from shortcomings. Hybrid methods try to capitalize on the advantages of each by using complementary information in an effort to get the best of both worlds. Among hybrid methods, the following subclasses may be distinguished based on the way the geometric information is exploited, that is (see also Fig. 2): 1) as initialization, 2) as constraint, or 3) in a coupled fashion. 

1) Additional Information Used Independently: In the first subclass, each type of information is taken into account in a separate and sequential way. Registration is decomposed into two independent steps, each one acting on a different type of information. Typically, geometric registration precedes, resulting in a rough alignment of the two images. Subsequently, iconic registration is performed to refine the result. 

a) Exploiting Landmarks Information: Johnson and Christensen initialized their consistent intensity algorithm with the result of a consistent landmark approach in [379]. The landmark and intensity registration were solved independently in an iterative way until a criterion on the number of iterations was met. Paquin et al. proposed a multiscale approach for hybrid image registration [380]. The authors identified bony structure landmarks and used them to coarsely align the images. In the finer levels, intensity-based deformable registration was performed. Yin et al. [381] inferred the optimal displacements of a cubic -spline FFD model by alternately minimizing the sum October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

of squared intensity differences and the distance between corresponding landmarks. 

b) Exploiting Surface Information: Liu et al. [274] proposed a hybrid algorithm that combined surface and volume information to register cortical structures. The algorithm was initialized with the result of a volumetric approach [119] and was subsequently refined using a surface warping method. Postelnicu et al. [382] started from the geometric registration, propagated the result to the whole volume using a biophysical model of the brain and refined it with a nonlinear optical flow registration algorithm. Gibson et al. [383] presented an approach where brain images are initially registered using an intensity-based method [67] and the result is refined by cortical surface registration [57]. Auzias et al. investigated the use ofthe diffeomorphic sulcal-based cortical registration (DISCO) [92] in collaboration with an intensity method (DARTEL [97]). The methods were used in a sequential manner. 

c) Exploiting Segmented Structures Information: Camara et al. [384] presented an approach where the result of the registration of segmented structures is refined by iconic registration. 

2) Additional Information Used as Constraint: Using one type of information independently of the other to initialize the following step usually results in an increase ofthe robustness of the registration procedure. However, there is no guarantee that the correspondences that were established during the previous step will be preserved. To overcome this limitation, a number of researchers have proposed to use the correspondences that were estimated during the first step to constrain the estimation of the correspondences during the following step. The spatial influence of these constraints varies from point-wise to global. 

a) Additional Information Used as Soft Constraint: The Hellier and Barillot proposed to couple dense and landmark-based approaches for nonrigid brain registration in [272]. In a first step, sulci were extracted and modeled as active ribbons. Then, a matching point algorithm was used to establish geometric correspondences. These correspondences were subsequently used in a robust function as constraints with local spatial support. Hartkens et al. combined normalized mutual information with geometric cues to tackle brain registration in [385]. Two kinds of geometric cues were employed, landmarks and surfaces. The correspondences for the landmarks were fixed while the surface correspondences were estimated in an ICP fashion. The ratio between the iconic and geometric terms was calculated automatically based on their derivatives. Papademetris et al. [386] used sulcal constraints to constrain iconic registration. A robust point matching method was used to establish correspondences between the sulcal landmarks while accounting for outliers. The matching criterion comprised an intensity similarity term and a term ensuring that the estimated deformation field adhered to the point correspondences. 

Rohr et al. [387] used the local correlation coefficient as intensity similarity criterion along with the adherence to point correspondences to register electrophoresis images. Avants et al. [91] added a landmark inexact matching term in the LDDMM framework in order to compare human and chimpanzee cortices. Landmarks were provided manually to establish either anatomical or functional correspondences between the two species. 

Azar et al. proposed a user-guided registration method [388]. The proposed algorithm iterated between estimating the transformation that maps one image to another and the estimation of two dense deformation fields. The landmark-based deformation field was initialized by using the user provided landmark correspondences and TPS interpolation. In subsequent iterations it was estimated by taking into account the landmark correspondences and the transformation of the previous iteration. The intensity-based deformation field was estimated by minimizing an intensity based similarity criterion while taking into account the transformation of the previous iteration. The transformation was given as an adaptive combination of the intensityand landmark-based deformation fields. Landmark information was weighted more in their vicinity of landmarks. This method was able to incorporate any intensity-based algorithm though it could not guarantee convergence. 

Wörz and Rohr proposed a spline-based registration framework that uses both intensity and landmark information [389]. The authors proposed to estimate a dense deformation field by using a set of corresponding landmarks and their localization uncertainties. The solution of the registration problem was a compromise between matching the image data, being regular and being close to the landmark-based deformation field. Biesdorf et al. presented a similar approach in [390]. The difference was that a local measure of mutual information was used as an intensity criterion. Lu et al. [391] incorporated landmark information in the diffeomorphic Demons registration algorithm [99]. The authors proposed to include the sum of squared landmark Euclidean distances in the matching criterion along with point-wise mutual information [392]. 

b) Additional Information Used as Hard Constraint: While most methods establish geometric correspondences and then encourage the intensity driven deformation field to comply with them without guaranteeing their preservation, Joshi et al. [393] imposed geometric correspondences as hard constraints. First correspondences were established between the cortical gray/white matter and gray/CSF surfaces using sulcal constraints. The correspondences were then propagated to the whole cortical volume with the use of an harmonic map. Following that, the dense deformation field was refined by considering image intensity information under the hard constraint that the deformation is zero for the previously registered surfaces. 

3) Coupled Approaches: In the previous approaches, the information flows in one direction. By formulating the problems in a decoupled way, iconic registration may profit from geometric methods either by being initialized closer to the solution or by being driven by an extra force of adherence to correspondences. However, geometric registration does not benefit from iconic registration because its solution is independently obtained. In this class of methods, the two problems are unified and solved by minimizing a single objective function simultaneously. As a consequence, the solution of each problem takes advantage of the information coming from the other problem, and the final solution of the registration is consistent with both types of information. 

Cachier et al. [271] proposed such a universal energy function for the problem of deformable registration. The coupling October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

of the two problems was performed through the introduction of an auxiliary smooth deformation field. The authors proposed to extract sulci modeled as point distributions and use them in the coupled formulation to accomplish brain registration. The problem was solved by iterating between three steps: 1) solving for the deformation that minimizes the iconic criterion, 2) solving the geometric problem by establishing correspondences between the closest points of the geometrical structures, 3) and finally opting for a smooth deformation that respects both iconic and geometric constraints. 

Joshi et al. [394] proposed an approach to couple surface- and intensity-based registration. An approach to tackle surface registration is to map both surfaces to a sphere and perform registration there. Joshi et al. proposed to additionally map the interior brain volumes to the interior of the spheres through harmonic maps. Then, correspondences can be established by involving the complete sphere domain, or both the surface and iconic information at the same time. 

Sotiras et al. [148] presented a coupled approach that aims to simultaneously estimate the correspondences between two landmark sets, and a dense displacement field parametrized by cubic -splines that maps one image space to another. The problem was formulated as a first-order Markov Random Field described by a two-layer undirected graph. The graph nodes represent the latent variables (displacement parameters and landmark correspondences), while the edges represent the relationships between the variables. The first layer of the graph modeled the iconic registration problem, while the second layer modeled the geometric correspondence problem. Inter-layer edges imposed the consistency between the two problems by approximating a coupling constraint. 

Some of the limitations of this work were addressed in subsequent attempts. Honnorat et al. [395] used the exact $L _ { 2 }$ distance to couple the geometric and iconic information for the problem of guide-wire tracking. The inner product was developed to allow its modeling by pairwise relations. Kurkure et al. [396] used learned higher-order potential for the layer of the graph that models the geometric problem. As a consequence, the requirement for a global linear registration was reduced. 

Siless et al. [397] proposed a coupled approach based on the diffeomorphic Demons algorithm [99]. The authors proposed to define the update field as the addition of an intensity-based update field and a geometric-based update field. The intensitybased update field was calculated as in [99]. The geometricbased update field was estimated by minimizing the squared Euclidean distance between each point and its closest one. In a subsequent work, Siless et al. extended log-domain diffeomorphic demons [47] to take into account geometric information represented in the space of currents [398]. Cifor et al. [399] also extended [47] to take into account geometric information. 

## IV. OPTIMIZATION METHODS

The aim of optimization is to infer the optimal transformation (see Section II) that best aligns two images according to an objective function comprising a matching term (see Section III) and a regularization term [see (1)]. As a consequence, the choice of the optimization methods impacts the quality of the obtained result. 

Optimization methods may be separated into two categories based on the nature of the variables that they try to infer (see Fig. 3): 1) continuous, and 2) discrete. The first class ofmethods solves optimization problems where the variables assume real values. On the contrary, methods in the second class solve problem the variables take values from a discrete set. Both classes of methods are constrained with respect to the nature of the objective function as well as the structure to be optimized. Heuristic and metaheuristic methods do not bear the previous constraints. However, they do not enjoy theoretical guarantees regarding the optimality of the solution. 

## A. Continuous Optimization

Continuous optimization methods are constrained to problems where the variables take real values and the objective function is differentiable. Image registration is a problem where the application of continuous optimization methods has been studied. Continuous optimization methods estimate the optimal parameters following an update rule of the following form: 

$$
\pmb {\theta} _ {t + 1} = \pmb {\theta} _ {t} + \alpha_ {t} \mathbf {g} _ {t} (\pmb {\theta} _ {t})\tag{9}
$$

where denotes the vector of parameters of the transformation, indexes the number of iteration, $\alpha _ { t }$ is the step size or gain factor, and defines the search direction. The search direction is calculated by taking into account both the matching and the regularization term. Therefore, it should be written as $\mathbf { g } _ { t } ( \mathcal { M } ( \pmb { \theta } _ { t } ) + \mathcal { R } ( \pmb { \theta } _ { t } ) )$ . Nonetheless, we prefer the use of $\mathbf { g } _ { t } ( \pmb \theta _ { t } )$ in order to reduce the clutter of unnecessary notation. 

There are various ways to define the previous parameters. For example, the step size may be constant, decrease with each iteration or such that it minimizes the objective function along the search direction (exact or inexact line search). The search direction can be specified by exploiting only first-order information $\mathrm { o r } ,$ for example, by also taking into consideration second-order information. It is the choice of these parameters that distinguishes different methods. 

Commonly used methods include (see also Fig. 3): 1) gradient descent (GD), 2) conjugate gradient (CG), 3) Powell’s conjugate directions, 4) Quasi-Newton (QN), 5) Levenberg-Marquardt (LM), and 6) stochastic gradient descent. Klein et al. [400] reported a study comparing optimization strategies in image registration using mutual information as similarity metric and cubic -spline FFDs as deformation model. 

1) Gradient Descent Methods: An approach to optimize the objective function is by following the direction that decreases the energy, or its negative gradient. In other words, the direction is given as $\mathbf { g } = - \nabla _ { \boldsymbol { \theta } } ( \pmb { \theta } )$ . Klein et al. [400] studied two variants of gradient descent. The first employed a function of the step size that decayed with each iteration, while the second was based on the inexact line search algorithm of Moré and Thuente [401]. Other line strategies include keeping the step size fixed, monotone line search [402], line search and golden section search [403]. 

Gradient descent has been used to solve various registration problems. In the LDDMM framework, usually posed in a variational setting, gradient descent is often used to solve the problem [67], [72], [80]. Johnson and Christensen’s consistent registration approach [379] as well as Rueckert et al.’s FFD registration algorithm [135] were also based on a gradient descent optimization scheme. Without trying to give a full account of all registration methods that employ gradient descent, let us also cite two more variational approaches [26], [307]. 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/41108bf2-41de-4b78-b5a2-883a95e73ab5/0132f9ca03b93bb84b7ac3fdca022e023b8aa91db932f3a8503e5eb19ee5ac9e.jpg)



Fig. 3. Classification of optimization methods.


2) Conjugate Gradient Methods: Techniques that have better convergence rates than gradient descent have also been tested. Conjugate gradient descent methods try to exploit the knowledge conveyed by the previous gradients and propose a search direction that does not follow the new gradient but is conjugate to the previous direction. Thus, the direction now is given as $\mathbf { g } _ { t } = f ( \nabla _ { \boldsymbol { \theta } } ( \pmb { \theta } _ { t } ) , \mathbf { g } _ { t - 1 } )$ , where usually denotes a linear combination, $\mathbf { g } _ { t } = - \nabla _ { \boldsymbol { \theta } } \bigl ( \pmb { \theta } _ { t } \bigr ) + \beta _ { t } \mathbf { g } _ { t - 1 }$ . Different ways to define the weighting factor $\beta _ { t }$ . Among the well-known formulas for $\beta _ { t }$ , one may cite the Fletcher-Reeves [404], the Polak-Ribière [405], the Polak-Ribière-Polyak [406] and the Hestenes-Stiefel [407]. For a review on CG methods, the interested reader is referred to the work of Hager and Zhang [408]. 

Some examples of registration methods that use conjugate gradient descent as an optimizer are [71], [82], [382], [393]. An interesting approach tailored for FFD image registration using a preconditioned gradient scheme was presented in [409]. Tustison et al. [409] observed that problematic energy topologies appear in the standard gradient schemes for FFD image registration. This is caused by the nature of the uniform -splines that leads to disproportionate weighting of the control points. The authors proposed an approach to account for this fact by normalizing the gradient based on the spline basis functions. 

3) Powell’s Conjugate Directions Method: Powell’s optimization approach or the Direction Set method [403] is another method that has been used in image registration. Powell’s method aims to minimize the objective function by following conjugate directions. Contrary to the CG methods, the conjugate directions are calculated without the use of gradient information. The basic procedure that Powell proposed sets the initial direction to the basis vectors $\mathbf { g } ^ { i } = \mathbf { e } ^ { i } , i = 1 , \ldots , N ;$ optimizes along each parameter axis independently from the rest; performs the replacement $\mathbf { g } _ { t } ^ { i } = \mathbf { g } _ { t - 1 } ^ { i + 1 }$ while adding $\mathbf { g } _ { t } ^ { N } = \pmb { \theta } _ { t - 1 } - \pmb { \theta } _ { 0 }$ and iterates until convergence. 

Powell’s method is gradient free and has been applied in low degrees of freedom registration tasks e.g., [331], [336], [337], [351], [356]. A drawback of Powell’s method is that it tends to find search directions that are linearly dependent [403]. As a consequence, the optimization fails even for moderate scale problems. 

4) Quasi-Newton Methods: Another class of optimization methods that has been tested in registration applications is that of Quasi-Newton (QN) methods [403]. This class of methods aims to accumulate information from the previous iterations and take advantage of it in order to achieve better convergence. More specifically, these methods aim to estimate the inverse Hessian matrix $H ^ { - 1 } ( \pmb \theta )$ and use it to define the search direction. Thus, the search direction is defined as $\mathbf { g } = - \hat { H } ^ { - 1 } ( \pmb { \theta } ) \nabla _ { \theta } ( \pmb { \theta } )$ , where the denotes that an approximation is used (the true Hessian is used in the case of Newton’s or the Newton–Raphson method). Two main algorithms exist in this category, the Davidon–Fletcher–Powell (DFP) and the Broyden–Fletcher–Goldfarb–Shanno (BFGS). BFGS is considered to be more efficient than DFP [410], [411]. 

A version of BFGS that uses less memory (L-BFGS) was tested in [400]. Other efforts where researchers have investigated the use of Quasi-Newton methods in image registration can be found in [100], [152], [303], [349]. 

5) Gauss-Newton Method: An optimization method of the same family is the Gauss-Newton (GN) algorithm. It is devised to solve optimization problems involving sum of squared function values. This is of particular interest for image registration as this type of objective function is common when aligning images of the same modality. This algorithm does not require the computation of second derivatives. Instead, the Hessian is approximated by ignoring derivatives higher than first order with $\mathbf { \hat { H } } = 2 J ^ { T } J$ where denotes the Jacobian. The search direction is now given as $\mathbf { g } = - ( J ^ { T } ( \pmb { \theta } ) J ( \pmb { \theta } ) ) ^ { - 1 } \nabla _ { \theta } ( \pmb { \theta } )$ 

The Gauss-Newton optimizer has been used in [79], [230], [240]. The Gauss-Newton algorithm is frequently used in the Demons registration framework to optimize the similarity measure when tackling mono-modal registration [41], [44], [56], [57], [99]. In the demons registration setting, an extension of Gauss-Newton by Malis [43] was employed to derive the symmetric demons forces [47], [50]. This algorithm exploits more knowledge with respect to the problem at hand. More specifically, it takes advantage of the fact that when the images are aligned, the gradient of the source can be approximated by the gradient of the target. Recently, Zikic et al. [412] proposed a preconditioning scheme that improves the convergence speed of registration algorithms. The scheme is based on normalizing the length of the point force vectors. 

6) Levenberg-Marquardt Algorithm: A method related to the previous one that has been applied to the problem of image registration is the Levenberg-Marquardt algorithm. The search direction in this case is given by: $\mathbf { g } = - ( \hat { H } ^ { - 1 } ( \pmb { \theta } ) + \zeta \mathbf { I } ) \nabla _ { \theta } ( \pmb { \theta } )$ . is the identity matrix and is a weighting factor that regulates the performance of the optimizer with respect to its speed and stability. By decreasing its value, greater speed may be achieved. At the limit, when equals to zero, we fall to the previous algorithm. On the contrary, when its value increases, the stability increases as well. 

For some applications of the LM approach the interested reader is referred to [97], [136], [155], [156]. Based on the LM algorithm, Thevanez and Unser [413] proposed an efficient optimizer for mutual information driven registration. Kybic and Unser [136] compared the LM algorithm with GD, GD with a quadratic step size estimation and CG to find that it performs the best for an FFD registration task. 

7) Stochastic Gradient Descent Methods: The aforementioned techniques cover the deterministic gradient methods that are used most often to solve the optimization problems that arise when tackling image registration. In medical image registration, the computation of the derivative information can be computationally demanding because of the great dimensionality of both the data and the search space. Thus, to alleviate the computational burden, researchers have investigated the use of stochastic gradient approaches. Their update rule is based on an approximation of the gradient, or $\pmb { \theta } _ { t + 1 } = \pmb { \theta } _ { t } + \alpha _ { t } \hat { \bf g } _ { t } ( \pmb { \theta } _ { t } )$ 

The variants of the stochastic gradient approach differ with respect to how the gradient is approximated. In [400], three approaches were discussed. The first one, referred to as 

Kiefer-Wolfowitz (KW), approximates the gradient by a finite difference scheme. The second one, known as Simultaneous Perturbation (SP), estimates the gradient by perturbing it not along the basis axis but instead along a random perturbation vector $\pmb { \Delta }$ whose elements are independent and symmetrically Bernoulli distributed. The last method was proposed by Robbins and Monro (RM). It is more general, in the sense that it only assumes that an approximation of the gradient exists. This method uses a step-size that decreases with time in order to decrease the inaccuracy. [400] estimated the gradient by using a subset of the image voxels sampled uniformly. The conclusion of [400] is that the RM method performs best. 

The RM method was extended in two subsequent works by employing adaptive image-driven strategies. Klein et al. [414] presented an adaptive step mechanism, while Bhagalia et al. [415] proposed an edge-driven importance sampling to improve the gradient approximation. Stochastic gradient descent schemes have been applied in image registration settings that employ lower degrees of freedom deformation models (e.g., global linear or cubic -spline FFDs). For some applications of stochastic gradient see [147], [328], [329], [359]. 

8) Constrained Optimization Methods: All the previous approaches aim to solve an unconstrained optimization problem. $\mathrm { A s }$ discussed in Section II-D, constrained optimization problems arise when trying to impose task-specific conditions on the deformation field. The solution of such optimization problems is more challenging. The optimization strategies that are usually employed transform the constrained to an unconstrained one that can be solved efficiently. For example, a log-barrier method was used in [230]. Another way to solve the problem is by augmenting the dimensionality of the problem using the method of Lagrange multipliers [235], [237]. 

## B. Discrete Optimization

Discrete optimization methods are constrained to problems where the variables take discrete values. Recently, discrete MRF formulations have been investigated to tackle image registration. 

An MRF is a probabilistic graphical model represented by an undirected graph ${ \mathcal { G } } ,$ consisting of set of vertices and a set of edges $\mathcal { E } ~ ( \mathcal { G } ~ = ~ \{ \mathcal { V } , \mathcal { E } \} )$ . The set of nodes encodes the random variables, while the set of edges represents the relationships between the variables. The random variables take values in a discrete label set ${ \mathcal { L } } .$ The corresponding energy is the sum of all unary potentials $\mathcal { U } _ { p }$ of the nodes $p \in \mathcal { V } \left( \mathrm { i . e . } \right.$ , data cost) along with the pairwise potentials $\mathcal { P } _ { p q }$ (i.e., regularization cost) modeled by the edges connecting nodes $p$ and $q \ ( { \mathrm { i . e . , } } p q \in { \mathcal { E } } )$ Minimizing the previous energy results in an assigning to each random variable an optimal label $l _ { p } ^ { \star }$ 

Discrete optimization methods can be classified according to the techniques they employ into three categories (see also Fig. 3): 1) graph-based methods, 2) message passing methods, and 3) linear-programming (LP) approaches. 

1) Graph-Based Methods: The first class ofmethods is based on the max-flow min-cut principle [416] that states that the maximum amount of flow that can pass from the source to the sink is equal to the minimum cut that separates the two terminal nodes. The two terminal nodes are defined as source and sink October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 

depending on the direction of their edges. The cost of a cut is given by the sum ofthe weights ofthe edges that were removed. 

Greig et al. [417] showed how to calculate the exact maximum a posteriori estimation for the case of the Ising model through a single graph cut computation. Boykov et al. [418] proposed the -expansion algorithm that extended [417] to the multi-label case. This algorithm starts from an initial labeling and then checks every label to see if the energy may be decreased by allowing any set of nodes to change their label to the one under study. The optimal labeling at each iteration is estimated by performing a single graph cut. 

In medical image registration, -expansion is the optimizer used by Tang and Chung [419], So et al. [420]–[422] and Liao and Chung [326]. The authors constructed a graph the size ofthe image assuming a 6-connectivity scheme and densely sampled the solution space resulting in a large set of candidate solutions. The size of the graph as well as the large label set resulted in important computational times. 

2) Belief Propagation Methods: Belief propagation (BP) methods [423] constitute the second class of methods. These methods are based on local message exchange between the nodes of the graph and then backtracking to recover the best solution to the problem. Belief propagation methods can provide an exact inference for chain and tree-structured graphs. In the case of graphs that contain loops, Loopy Belief propagation methods have been shown to converge to satisfactory solutions [424], [425]. 

A drawback related to the messages is the large storage requirement when a large set of solutions is involved. Yang et al. [426] proposed a constant space BP method that does not depend on the number of labels. The basic idea of the method was to a apply a coarse-to-fine strategy to the solution space so that the overall complexity remains constant. The numbers of labels decreased from coarser to finer levels by keeping only the ones for whose the cost was the smallest. Heinrich et al. [427] applied this technique in a discrete registration setting to recover respiratory motion. 

Shekhovtsov et al. [428] proposed an efficient MRF deformation model for nonrigid image matching by decomposing the original grid graph into two isomorphic layers. The nodes of each layer modeled the displacement along each axis. Nodes placed at corresponding positions in each layer were connected with an edge that modeled the data matching term. Intra-layer edges encoded the regularization term. This decomposition reduced the number ofoperations required to update the messages. Lee et al. extended this model to the case [429]. The graph was decomposed into three layers and ternary interactions were used to model the data cost. 

Liu et al. [430] used the decomposed model [428] along with loopy BP to match SIFT-descriptors along the flow vectors. Kwon et al. proposed a similar approach that matches dense local descriptors using a higher-order smoothness prior [431]. 

3) Linear-Programming Approaches: The last class of methods comprises techniques that are based on Linear Programming. These approaches aim to solve an LP relaxation of the original problem that is in general -hard. Komodakis et al. [432], [433] cast the original problem as a linear integer program and proposed a method (FastPD) that takes into account the primal and dual LP relaxations. 

Glocker et al. [434], [435] used FastPD to infer the displacements of a grid-based deformation model in image registration. Hard constraints on the set of solutions, imposed through the construction of the label set, enforced the diffeomorphic property on the deformation field despite the use of a simple firstorder regularization term. Glocker et al. extended this method to tackle atlas-based registration in [436], and to knowledge-based registration with the use of learned pairwise relations in [177]. Ou et al. [323] used it to solve feature-based registration, while Sotiras et al. to solve diffusion tensor registration [437] and symmetric iconic registration [145]. 

Sotiras et al. used this optimizer to tackle group-wise registration [438], [439]. Savinaud et al. extended this method to multi-channel images [440]. These methods modeled the registration problem with the use of an -layer graph where intra-layer edges encoded a smoothing term and inter-layer edges encoded the data matching term. Zikic et al. [441] tackled linear registration by using FastPD to perform inference in a graph where each node encoded a different parameter of the transformation, while the edges relating them modeled their interactions. 

TRW-S or sequential tree-reweighted message passing is also based on an LP relaxation. The algorithm aims to solve the dual of the relaxation that provides a lower bound of the optimal MRF energy. The goal is to maximize the lower bound that is given by a convex combination of trees. 

Shekhovtsov et al. [428] used it to optimize their efficient decomposed MRF deformation model. Kwon et al. [442] used TRW-S to perform inference in a factor graph that models higher-order spatial smoothness constraints for image registration. Sotiras et al. used it to perform hybrid registration [148]. Lee et al. [443] used TRW-S to solve the optical flow estimation problem based on an adaptive convolution kernel prior. 

## C. Miscellaneous

The continuous and discrete methods are limited regarding what objective functions and structures they can optimize. Heuristic and metaheuristic methods, on the contrary, can handle a wide range of problems and explore large solution spaces. Nevertheless, they are not able to provide any guarantee with respect to the optimality of the solution. 

1) Greedy Approaches: Making at each step the locally optimal choice is an approach that has been used in image registration. This greedy strategy requires the definition of a set of plausible solutions and a score function. Being gradient free and intuitive, it was applied to tackle the problem of featuredriven image registration. The candidate sets were constructed in a multi-resolution fashion while a standard similarity measure was used. More information about the practical implementation of this strategy can be found in [119], [274], [320]–[322]. 

2) Evolutionary Algorithms: Evolutionary algorithms have been used in medical image registration to mainly tackle linear registration [444]. These algorithms derive from the theory of evolution and natural selection. They start from an initial set of solutions that are ranked according to a fitness measure and a subset of them is chosen in a stochastic fashion to generate a new set of solutions. The new set of solutions is generated by adapting the current set following a nature-motivated strategy such as mutation. In [400], the covariance matrix adaptation method was investigated [445] and found to converge slowly. For a more elaborated presentation and comparison of state-ofthe-art evolutionary methods for image registration the interested reader is referred to the work of Santamaria et al. [444]. 

## V. DISCUSSION

Deformable registration is a mature field that has been extensively studied. As a consequence, an important body of research work has been devoted to its improvement and application in clinical settings. In this review, we have made an effort to provide a comprehensive survey of the recent developments in the field of deformable medical image registration. Our approach was structured around the three core registration components, 1) deformation models, 2) matching criteria, and 3) optimization methods. For every component, particular emphasis was placed on classifying the methods appertaining to it according to their theoretical foundations. We focused our presentation on giving an account of recent approaches that have not be be covered in previous reviews. Let us now summarize the contents of this paper. 

In Section II we have presented the transformation models for deformable image registration. We discussed physics-based models (see Section II-A) which provide transformations that comply with a physical model. The transformation is estimated through the solution of a PDE that can be computationally demanding. Interpolation-based methods were presented in Section II-B). These models do not assume, in general, that the deformed object behaves according to a natural law. Instead, they exploit interpolation and approximation theory to construct the deformation field. In Section II-C we discussed knowledge-based approaches that exploit our knowledge regarding the problem through the use of more informed priors at the cost of being constrained to well-defined settings. We concluded this section by presenting constraints (see Section II-D) that have been devised to enforce certain properties on the resulting transformation. 

In Section III we have classified similarity criteria based on the type of information they exploit. We have presented intensity-based matching criteria in Section III-B according to whether they tackle mono-modal or multi-modal registration problems. In the mono-modal case, the use of standard similarity criteria (e.g., SSD or SAD) involving either intensities or multi-channel data extracted from the image through the application of filters is well-accepted by the community. In the multi-modal case, the use of information theoretic measures has become the prevalent solution. In Section III-A, we presented registration approaches that exploit geometric information. The presentation was organized according to the unknown variables the methods estimate. We concluded the section by presenting coupled approaches that opt to bridge the gap between the iconic and the geometric methods (see Section III-C). 

The third component of registration, optimization, is discussed in Section IV. Registration is an inherently continuous problem. As a consequence, continuous optimization methods have been the main driving force behind registration algorithms. These methods are presented in Section IV-A. Recently, discrete optimization techniques have been proposed to tackle deformable registration. We discuss these approaches in Section IV-B. Heuristic and metaheuristic approaches are briefly introduced in Section IV.C. 

Image registration is a particularly active field of research. New methods, spanning all aspects of registration, are devised that tackle the shortcomings of the existing ones resulting in a fluid research domain. In this review, we opted to map the research field by reporting the recent advances related to the methodological aspects of registration. 

An important topic that was not covered is the evaluation of registration methods. Evaluation of registration methods is a particularly difficult problem because of the lack of a “ground truth.” The absence of knowledge of correspondences between images makes the quantitative validation of the registration performance a challenging task. Moreover, because of the different requirements of the applications that are based on deformable registration, the notion of correspondence should vary according to application context, aiming to properly characterize error [446]. 

Nonetheless, the increasing availability of annotated data sets (e.g., the LONI Probabilistic Brain Atlas [447], the Internet Brain Segmentation Repository - IBSR [448], the CUMC12 dataset2 acquired at the Columbia University Medical Center, the MGH10 dataset2 scanned at the MGH/MIT/HMS Athinoula A. Martinos Center for Biomedical Imaging) has made possible evaluation studies like the one by Klein et al. [449]. Moreover, the development of evaluation projects for image registration (i.e., nonrigid image registration evaluation project—NIREP [450]) and the increasing understanding regarding the use of surrogate measures for the measurement of the accuracy of registration [451] will further facilitate the comparison between different algorithms. 

Landmark correspondences can also be used for the evaluation of registration accuracy. Manual identification and matching of landmarks across scans is a tedious task. As a consequence few datasets are available providing such reference standards. One may cite the POPI model [452] containing 40 landmarks in every frame of a lung CT acquisition, or the CT dataset made available by Castillo et al. [453] with landmarks in the maximum inhale and exhale phase. The development of dedicated methods for reference standard construction [454] and the organization of registration challenges [455] create the necessary conditions for objective comparison of registration methods. 

The increased availability of data along with the publication of the source code of the methods will lead to evaluation studies that will allow us to quantify the performance ofthe registration components and draw conclusions regarding their applicability in specific registration settings. 



Authorized licensed use limited to: FUDAN UNIVERSITY. Downloaded on October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 



## ACKNOWLEDGMENT

The authors would like to thank the anonymous reviewers for their helpful and constructive comments that greatly improved the paper. 

## REFERENCES



[1] L. G. Brown, “A survey of image registration techniques,” ACM Comput. Surv., vol. 24, no. 4, pp. 325–376, 1992. 





[2] J. A. Maintz and M. A. Viergever, “A survey of medical image registration,” Med. Image Anal., vol. 2, no. 1, pp. 1–36, 1998. 





[3] J. V. Hajnal, D. L. Hill, and D. J. Hawkes, Medical Image Registration. Boca Raton, FL: CRC Press, 2001. 





[4] B. Zitova and J. Flusser, “Image registration methods: A survey,” Image Vis. Comput., vol. 21, no. 11, pp. 977–1000, 2003. 





[5] J. Modersitzki, Numerical Methods for Image Registration. New York: Oxford Univ. Press, 2004. 





[6] A. Goshtasby, 2-D and 3-D Image Registration for Medical, Remote Sensing, and Industrial Applications. Hoboken, NJ: Wiley, 2005. 





[7] R. Szeliski, “Image alignment and stitching: A tutorial,” Foundat. Trends Comput. Graph. Vis., vol. 2, no. 1, pp. 1–104, 2006. 





[8] B. Fischer and J. Modersitzki, “Ill-posed medicine—An introduction to image registration,” Inverse Problems, vol. 24, no. 3, p. 034008, 2008 





[9] J. Modersitzki, FAIR: Flexible Algorithms for Image Registration. Philadelphia, PA: SIAM, 2009. 





[10] A. A. Goshtasby, Image Registration: Principles, Tools and Methods. New York: Springer, 2012. 





[11] J. Hadamard, Lectures on the Cauchy’s Problem in Linear Partial Differential Equations. New Haven, CT: Yale Univ. Press, 1923. 





[12] D. Fleet and Y. Weiss, “Optical flow estimation,” in Handbook of Mathematical Models in Computer Vision. New York: Springer Verlag, 2006, pp. 237–257. 





[13] S. Baker, D. Scharstein, J. P. Lewis, S. Roth, M. J. Black, and R. Szeliski, “A database and evaluation methodology for optical flow,” Int. J. Comput. Vis., vol. 92, no. 1, pp. 1–31, 2010. 





[14] M. Holden, “A review of geometric transformations for nonrigid body registration,” IEEE Trans. Med. Imag., vol. 27, no. 1, pp. 111–128, Jan. 2008. 





[15] C. Broit, “Optimal registration of deformed images,” Ph.D. dissertation, Univ. Pennsylvania, Philadelphia, 1981. 





[16] R. Bajcsy and S. Kovačič, “Multiresolution elastic matching,” Comput Vis., Graph., Image Process., vol. 46, no. 1, pp. 1–21, 1989. 





[17] J. C. Gee and R. Bajcsy, “Elastic matching: Continuum mechanical and probabilistic analysis,” Brain Warp., pp. 183–197, 1999. 





[18] C. Davatzikos, “Spatial transformation and registration of brain images using elastically deformable models,” Comput. Vis. Image Understand., vol. 66, no. 2, pp. 207–222, 1997. 





[19] G. E. Christensen and H. J. Johnson, “Consistent image registration,” IEEE Trans. Med. Imag., vol. 20, no. 7, pp. 568–582, Jul. 2001. 





[20] A. Leow, S.-C. Huang, A. Geng, J. Becker, S. Davis, A. Toga, and P. Thompson, “Inverse consistent mapping in 3D deformable image registration: Its construction and statistical properties,” in Int. Conf. Inf. Process. Med. Imag., 2005, pp. 493–503. 





[21] J. He and G. E. Christensen, “Large deformation inverse consistent elastic image registration,” in Int. Conf. Inf. Process. Med. Imag., 2003, pp. 438–449. 





[22] R. D. Rabbitt, J. A. Weiss, G. E. Christensen, and M. I. Miller, “Mapping of hyperelastic deformable templates using the finite element method,” in Proc. SPIE Vis. Geometry, 1995, pp. 252–265. 





[23] X. Pennec, R. Stefanescu, V. Arsigny, P. Fillard, and N. Ayache, “Riemannian elasticity: A statistical regularization framework for non-linear registration,” in Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2005, pp. 943–950. 





[24] I. Yanovsky et al., “Unbiased volumetric registration via nonlinear elastic regularization,” in Proc. 2nd MICCAI Workshop Math. Foundat. Computat. Anat., X. Pennec, Ed., 2008. 





[25] A. D. Leow, I. Yanovsky, M.-C. Chiang, A. D. Lee, A. D. Klunder, A. Lu, J. T. Becker, S. W. Davis, A. W. Toga, and P. M. Thompson, “Statistical properties of Jacobian maps and the realization of unbiased large-deformation nonlinear image registration,” IEEE Trans. Med. Imag., vol. 26, no. 6, pp. 822–832, Jun. 2007. 





[26] M. Droske and M. Rumpf, “A variational approach to nonrigid morphological image registration,” SIAM J. Appl. Math., vol. 64, no. 2, pp. 668–687, 2004. 





[27] C. Le Guyader and L. A. Vese, “A combined segmentation and registration framework with a nonlinear elasticity smoother,” Comput. Vis Image Understand., vol. 115, no. 12, pp. 1689–1709, 2011. 





[28] P. G. Ciarlet and G. Geymonat, “Sur les lois de comportement en élasticité non linéaire compressible,” C. R. Acad. Sci. Paris Sér. II, vol. 295, pp. 423–426, 1982. 





[29] M. Burger, J. Modersitzki, and L. Ruthotto, “A hyperelastic regularization energy for image registration,” SIAM J. Sci. Comput., vol. 35, no. 1, pp. B132–B148, 2013. 





[30] G. E. Christensen, R. D. Rabbitt, and M. I. Miller, “Deformable templates using large deformation kinematics,” IEEE Trans. Image Process., vol. 5, no. 10, pp. 1435–1447, Oct. 1996. 





[31] G. E. Christensen, S. C. Joshi, and M. I. Miller, “Volumetric transformation of brain anatomy,” IEEE Trans. Med. Imag., vol. 16, no. 6, pp. 864–877, Dec. 1997. 





[32] M. Bro-Nielsen and C. Gramkow, “Fast fluid registration of medical images,” in Visualizat. Biomed. Comput., 1996, pp. 265–276. 





[33] W. R. Crum, C. Tanner, and D. J. Hawkes, “Anisotropic multi-scale fluid registration: Evaluation in magnetic resonance breast imaging,” Phys. Med. Biol., vol. 50, no. 21, pp. 5153–5174, 2005. 





[34] N. D. Cahill, J. A. Noble, and D. J. Hawkes, “Fourier methods for nonparametric image registration,” in Int. Conf. Comput. Vis. Pattern Recognit., 2007, pp. 1–8. 





[35] Y. Wang and L. H. Staib, “Physical model-based non-rigid registration incorporating statistical shape information,” Med. Image Anal., vol. 4, no. 1, pp. 7–20, 2000. 





[36] E. D’Agostino, F. Maes, D. Vandermeulen, and P. Suetens, “A viscous fluid model for multimodal non-rigid image registration using mutual information,” Med. Image Anal., vol. 7, no. 4, pp. 565–575, 2003. 





[37] M.-C. Chiang, A. D. Leow, A. D. Klunder, R. A. Dutton, M. Barysheva, S. E. Rose, K. L. McMahon, G. I. De Zubicaray, A. W. Toga, and P. M. Thompson, “Fluid registration of diffusion tensor images using information theory,” IEEE Trans. Med. Imag., vol. 27, no. 4, pp. 442–456, Apr. 2008. 





[38] J.-P. Thirion, “Image matching as a diffusion process: An analogy with Maxwell’s demons,” Med. Image Anal., vol. 2, no. 3, pp. 243–260, 1998. 





[39] B. Fischer and J. Modersitzki, “Fast diffusion registration,” AMS Contemp. Math., Inverse Problems, Image Anal. Med. Imag., vol. 313, pp. 117–127, 2002. 





[40] X. Pennec, P. Cachier, and N. Ayache, “Understanding the “Demon’s algorithm”: 3D non-rigid registration by gradient descent,” in Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 1999, pp. 597–606. 





[41] T. Vercauteren, X. Pennec, E. Malis, A. Perchant, and N. Ayache, “Insight into efficient image registration techniques and the Demons algorithm,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2007, pp. 495–506. 





[42] P. Cachier, E. Bardinet, D. Dormont, X. Pennec, and N. Ayache, “Iconic feature based nonrigid registration: The PASHA algorithm,” Comput. Vis. Image Understand., vol. 89, no. 2–3, pp. 272–298, 2003. 





[43] E. Malis, “Improving vision-based control using efficient second-order minimization techniques,” in Proc. Int. Conf. Robot. Automat., 2004, pp. 1843–1848. 





[44] T. Vercauteren, X. Pennec, A. Perchant, and N. Ayache, “Non-parametric diffeomorphic image registration with the demons algorithm,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2007, pp. 319–326. 





[45] N. J. Higham, “The scaling and squaring method for the matrix exponential revisited,” SIAM J. Matrix Anal. Appl., vol. 26, no. 4, pp. 1179–1193, 2005. 





[46] C. Moler and C. Van Loan, “Nineteen dubious ways to compute the exponential of a matrix, twenty-five years later,” SIAM Rev., vol. 45, no. 1, pp. 3–49, 2003. 





[47] T. Vercauteren, X. Pennec, A. Perchant, and N. Ayache, “Symmetric log-domain diffeomorphic registration: A demons-based approach,” in Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2008, pp. 754–761. 





[48] N. D. Cahill, J. A. Noble, and D. J. Hawkes, “Demons algorithms for fluid and curvature registration,” in Proc. Int. Symp. Biomed. Imag., 2009, pp. 730–733. 





[49] N. D. Cahill, J. A. Noble, and D. J. Hawkes, “A Demons algorithm for image registration with locally adaptive regularization,” in Proc. Int.l Con. Med. Image Comput. Comput.-Assist. Intervent., 2009, pp. 574–581. 





[50] T. Mansi, X. Pennec, M. Sermesant, H. Delingette, and N. Ayache, “Ilogdemons: A demons-based registration algorithm for tracking incompressible elastic biological tissues,” Int. J. Comput. Vis., vol. 92, no. 1, pp. 92–111, 2011. 





[51] R. Stefanescu, X. Pennec, and N. Ayache, “Grid powered nonlinear image registration with locally adaptive regularization,” Med. Image Anal., vol. 8, no. 3, pp. 325–342, 2004. 





[52] A. Guimond, A. Roche, N. Ayache, and J. Meunier, “Three-dimensional multimodal brain warping using the demons algorithm and adaptive intensity corrections,” IEEE Trans. Med. Imag., vol. 20, no. 1, pp. 58–69, Jan. 2001. 





[53] A. Tristán-Vega, G. Vegas-Sánchez-Ferrero, and A.-F. Santiago, “Local similarity measures for demons-like registration algorithms,” in Proc. Int. Symp. Biomed. Imag., 2008, pp. 1087–1090. 





[54] M. Modat, T. Vercauteren, G. R. Ridgway, D. J. Hawkes, N. C. Fox, and S. Ourselin, “Diffeomorphic demons using normalized mutual information, evaluation on multimodal brain MR images,” in Proc. SPIE Med. Imag.: Image Process., 2010, pp. 76 232K-1–76 232K-8. 





[55] J.-M. Peyrat, H. Delingette, M. Sermesant, X. Pennec, C. Xu, and N. Ayache, “Registration of 4D time-series of cardiac images with multichannel diffeomorphic demons,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2008, pp. 972–979. 





[56] B. T. T. Yeo, T. Vercauteren, P. Fillard, J.-M. Peyrat, X. Pennec, P. Golland, N. Ayache, and O. Clatz, “DT-REFinD: Diffusion tensor registration with exact finite-strain differential,” IEEE Trans. Med. Imag., vol. 28, no. 12, pp. 1914–1928, Dec. 2009. 





[57] B. T. T. Yeo, M. R. Sabuncu, T. Vercauteren, N. Ayache, B. Fischl, and P. Golland, “Spherical demons: Fast diffeomorphic landmark-free surface registration,” IEEE Trans. Med. Imag., vol. 29, no. 3, pp. 650–668, Mar. 2010. 





[58] B. Fischer and J. Modersitzki, “Curvature based image registration,” J. Math. Imag. Vis., vol. 18, no. 1, pp. 81–85, 2003. 





[59] B. Fischer and J. Modersitzki, “A unified approach to fast image registration and a new curvature based registration technique,” Linear Al gebra Appl., vol. 380, pp. 107–124, 2004. 





[60] S. Henn, “A full curvature based algorithm for image registration,” J. Math. Imag. Vis., vol. 24, no. 2, pp. 195–208, 2006. 





[61] B. Glocker, N. Komodakis, N. Paragios, and N. Navab, “Approximated curvature penalty in non-rigid registration using pairwise MRFs,” in Adv. Vis. Comput., 2009, pp. 1101–1109. 





[62] B. Beuthien, A. Kamen, and B. Fischer, “Recursive Green’s function registration,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2010, pp. 546–553. 





[63] P. Dupuis, U. Grenander, and M. I. Miller, “Variational problems on flows of diffeomorphisms for image matching,” Q. Appl. Math., vol. 56, no. 3, pp. 587–600, 1998. 





[64] A. Trouvé, “Diffeomorphisms groups and pattern matching in image analysis,” Int. J. Comput. Vis., vol. 28, no. 3, pp. 213–221, 1998. 





[65] L. Risser, F. Vialard, R. Wolz, M. Murgasova, D. D. Holm, and D. Rueckert, “Simultaneous multi-scale registration using large deformation diffeomorphic metric mapping,” IEEE Trans. Med. Imag., vol. 30, no. 10, pp. 1746–1759, Oct. 2011. 





[66] S. Sommer, M. Nielsen, F. Lauze, and X. Pennec, “A multi-scale kernel bundle for lddmm: Towards sparse deformation description across space and scales,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2011, pp. 624–635. 





[67] M. F. Beg, M. I. Miller, A. Trouvé, and L. Younes, “Computing large deformation metric mappings via geodesic flows ofdiffeomorphisms,” Int. J. Comput. Vis., vol. 61, no. 2, pp. 139–157, 2005. 





[68] S. C. Joshi and M. I. Miller, “Landmark matching via large deformation diffeomorphisms,” IEEE Trans. Image Process., vol. 9, no. 8, pp. 1357–1370, Aug. 2000. 





[69] S. Marsland and C. J. Twining, “Constructing diffeomorphic representations for the groupwise analysis of nonrigid registrations of medical images,” IEEE Trans. Med. Imag., vol. 23, no. 8, pp. 1006–1020, Aug. 2004. 





[70] M. I. Miller, A. Trouvé, and L. Younes, “On the metrics and Euler-Lagrange equations of computational anatomy,” Annu. Rev. Biomed. Eng., vol. 4, no. 1, pp. 375–405, 2002. 





[71] M. I. Miller and L. Younes, “Group actions, homeomorphisms, and matching: A general framework,” Int. J. Comput. Vis., vol. 41, no. 1–2, pp. 61–84, 2001. 





[72] M. Vaillant et al., “Statistics on diffeomorphisms via tangent space representations,” NeuroImage, vol. 23, pp. S161–S169, 2004, Supplement 1. 





[73] A. Trouvé and L. Younes, “Metamorphoses through lie group action,” Foundat. Computat. Math., vol. 5, no. 2, pp. 173–198, 2005. 





[74] M. I. Miller, A. Trouvé, and L. Younes, “Geodesic shooting for computational anatomy,” J. Math. Imag. Vis., vol. 24, no. 2, pp. 209–228, 2006. 





[75] L. Younes, A. Qiu, R. L. Winslow, and M. I. Miller, “Transport of relational structures in groups of diffeomorphisms,” J. Math. Imag. Vis., vol. 32, no. 1, pp. 41–56, 2008. 





[76] L. Younes, F. Arrate, and M. I. Miller, “Evolutions equations in com putational anatomy,” NeuroImage, vol. 45, no. 1, pp. S40–S50, 2009. 





[77] M. F. Beg and A. Khan, “Symmetric data attachment terms for large deformation image registration,” IEEE Trans. Med. Imag., vol. 26, no. 9, pp. 1179–1189, Sep. 2007. 





[78] B. B. Avants, C. L. Epstein, M. Grossman, and J. C. Gee, “Symmetric diffeomorphic image registration with cross-correlation: Evaluating automated labeling of elderly and neurodegenerative brain,” Med. Image Anal., vol. 12, no. 1, pp. 26–41, 2008. 





[79] J. Ashburner and K. J. Friston, “Diffeomorphic registration using geodesic shooting and Gauss-Newton optimisation,” NeuroImage, vol. 55, no. 3, pp. 954–967, 2011. 





[80] Y. Cao, M. I. Miller, R. L. Winslow, and L. Younes, “Large deformation diffeomorphic metric mapping ofvector fields,” IEEE Trans. Med. Imag., vol. 24, no. 9, pp. 1216–1230, Sep. 2005. 





[81] Y. Cao, M. I. Miller, S. Mori, R. L. Winslow, and L. Younes, “Diffeomorphic matching of diffusion tensor images,” in Comput. Vis. Pattern Recognit. Workshop, 2006, p. 67. 





[82] J. Glaunès, M. Vaillant, and M. I. Miller, “Landmark matching via large deformation diffeomorphisms on the sphere,” J. Math. Imag. Vis., vol. 20, no. 1–2, pp. 179–200, 2004. 





[83] A. Leow, R. Thompson, H. Protas, and S.-C. Huang, “Brain warping with implicit representations,” in Proc. Int. Symp. Biomed. Imag., 2004, pp. 603–606. 





[84] J. Glaunès, A. Trouvé, and L. Younes, “Diffeomorphic matching of distributions: A new approach for unlabelled point-sets and sub-manifolds matching,” in Proc. Int. Conf. Computer. Vis. Pattern Recognit., 2004, pp. 712–718. 





[85] A. Leow, C. L. Yu, S. J. Lee, S. C. Huang, H. Protas, R. Nicolson, K. M. Hayashi, A. W. Toga, and P. M. Thompson, “Brain structural mapping using a novel hybrid implicit/explicit framework based on the level-set method,” NeuroImage, vol. 24, no. 3, pp. 910–927, 2005. 





[86] M. Vaillant and J. Glaunès, “Surface matching via currents,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2005, pp. 381–392. 





[87] A. Qiu, L. Younes, L. Wang, J. T. Ratnanather, S. K. Gillepsie, G. Kaplan, J. Csernansky, and M. I. Miller, “Combining anatomical manifold information via diffeomorphic metric mappings for studying cortical thinning of the cingulate gyrus in schizophrenia,” NeuroImage, vol. 37, no. 3, pp. 821–833, 2007. 





[88] J. Glaunès, A. Qiu, M. I. Miller, and L. Younes, “Large deformation diffeomorphic metric curve mapping,” Int. J. Comput. Vis., vol. 80, no. 3, pp. 317–336, 2008. 





[89] S. Durrleman, X. Pennec, A. Trouvé, P. Thompson, and N. Ayache, “Inferring brain variability from diffeomorphic deformations of currents: An integrative approach,” Med. Image Anal., vol. 12, no. 5, pp. 626–637, 2008. 





[90] S. Durrleman, X. Pennec, A. Trouvé, and N. Ayache, “Statistical models of sets of curves and surfaces based on currents,” Med. Image Anal., vol. 13, no. 5, pp. 793–808, 2009. 





[91] B. B. Avants, P. T. Schoenemann, and J. C. Gee, “Lagrangian frame diffeomorphic image registration: Morphometric comparison of human and chimpanzee cortex,” Medi. Image Anal., vol. 10, no. 3, pp. 397–412, 2006. 





[92] G. Auzias, O. Colliot, J. A. Glaunès, M. Perrot, J.-F. Mangin, A. Trouvé, and S. Baillet, “Diffeomorphic brain registration under exhaustive sulcal constraints,” IEEE Trans. Med. Imag., vol. 30, no. 6, pp. 1214–1227, Jun. 2011. 





[93] L. Younes, “Jacobi fields in groups of diffeomorphisms and applications,” Q. Appl. Math., vol. 65, no. 1, pp. 113–134, 2007. 





[94] S. Marsland and R. McLachlan, “A hamiltonian particle method for diffeomorphic image registration,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2007, pp. 396–407. 





[95] C. J. Cotter and D. D. Holm, “Singular solutions, momentum maps and computational anatomy,” 2006, arXiv:nlin/0605020. 





[96] V. Arsigny, O. Commowick, X. Pennec, and N. Ayache, “A log-Euclidean framework for statistics on diffeomorphisms,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2006, pp. 924–931. 





[97] J. Ashburner, “A fast diffeomorphic image registration algorithm,” NeuroImage, vol. 38, no. 1, pp. 95–113, 2007. 





[98] M. Bossa, M. Hernandez, and S. Olmos, “Contributions to 3D diffeomorphic atlas estimation: Application to brain images,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist.Intervent., 2007, pp. 667–674. 





Authorized licensed use limited to: FUDAN UNIVERSITY. Downloaded on October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 





[99] T. Vercauteren, X. Pennec, A. Perchant, and N. Ayache, “Diffeomorphic demons: Efficient non-parametric image registration,” NeuroImage, vol. 45, no. 1, pp. S61–S72, 2009. 





[100] M. De Craene, O. Camara, B. H. Bijnens, and A. F. Frangi, “Large diffeomorphic FFD registration for motion and strain quantification from 3D-US sequences,” in Proc. Int. Conf. Funct. Imag. Model. Heart, 2009, pp. 437–446. 





[101] M. Hernandez, M. N. Bossa, and S. Olmos, “Registration ofanatomical images using paths of diffeomorphisms parameterized with stationary vector field flows,” Int. J. Comput. Vis., vol. 85, no. 3, pp. 291–306, 2009. 





[102] L. Zagorchev and A. Goshtasby, “A comparative study of transformation functions for nonrigid image registration,” IEEE Trans. Image Process., vol. 15, no. 3, pp. 529–538, Mar. 2006. 





[103] X. Yang, Z. Xue, X. Liu, and D. Xiong, “Topology preservation evaluation of compact-support radial basis functions for image registration,” Pattern Recognit. Lett., vol. 32, no. 8, pp. 1162–1177, 2011. 





[104] F. L. Bookstein, “Principal warps: Thin-plate splines and the decomposition of deformations,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 11, no. 6, pp. 567–585, Jun. 1989. 





[105] F. L. Bookstein, “Thin-plate splines and the atlas problem for biomedical images,” in Proc. Int. Conf. Inf. Process. Med. Imag., 1991, pp. 326–342. 





[106] H. J. Johnson and G. E. Christensen, “Landmark and intensity-based, consistent thin-plate spline image registration,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2001, pp. 329–343. 





[107] J. Li, X. Yang, and J. Yu, “Compact support thin plate spline algorithm,” J. Electron. (China), vol. 24, no. 4, pp. 515–522, 2007. 





[108] X. Yang, Z. Zhang, and J. Pei, “Elastic image deformation using adaptive support radial basic function,” in Proc. Int. Conf. Wavelet Anal. Pattern Recognit., 2008, pp. 158–162. 





[109] K. Rohr and S. Wörz, “An extension of thin-plate splines for image registration with radial basis functions,” in Proc. Int. Symp. Biomed. Imag., 2012, pp. 442–445. 





[110] K. Rohr, H. S. Stiehl, R. Sprengel, T. M. Buzug, J. Weese, and M. Kuhn, “Landmark-based elastic registration using approximating thin-plate splines,” IEEE Trans. Med. Imag., vol. 20, no. 6, pp. 526–534, Jun. 2001. 





[111] G. Donato and S. Belongie, “Approximate thin plate spline mappings,” in Proc. Eur. Conf. Comput. Vis., 2002, pp. 13–31. 





[112] S. Marsland, C. Twining, and C. Taylor, “Groupwise non-rigid registration using polyharmonic clamped-plate splines,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2003, pp. 771–779. 





[113] V. Camion and L. Younes, “Geodesic interpolating splines,” in Proc. Workshop Energy Minimizat. Methods Comput. Vis. Pattern Recognit., 2001, pp. 513–527. 





[114] L. Younes, “Combining geodesic interpolating splines and affine transformations,” IEEE Trans. Image Process., vol. 15, no. 5, pp. 1111–1119, May 2006. 





[115] A. Mills, T. Shardlow, and S. Marsland, “Computing the geodesic interpolating spline,” in Proc. Int. Workshop Biomed. Image Registrat., 2006, pp. 169–177. 





[116] D. Ruprecht, R. Nagel, and H. Müller, “Spatial free-form deformation with scattered data interpolation methods,” Comput. Graph., vol. 19, no. 1, pp. 63–71, 1995. 





[117] J. A. Little, D. L. G. Hill, and D. J. Hawkes, “Deformations incorporating rigid structures,” Comput. Vis. Image Understand., vol. 66, no. 2, pp. 223–232, 1997. 





[118] N. Arad, N. Dyn, D. Reisfeld, and Y. Yeshurun, “Image warping by radial basis functions: Application to facial expressions,” CVGIP: Graph. Models Image Process., vol. 56, no. 2, pp. 161–172, 1994. 





[119] D. Shen and C. Davatzikos, “HAMMER: Hierarchical attribute matching mechanism for elastic registration,” IEEE Trans. Med. Imag., vol. 21, no. 11, pp. 1421–1439, Nov. 2002. 





[120] M. Fornefett, K. Rohr, and H. S. Stiehl, “Radial basis functions with compact support for elastic registration ofmedical images,” Image Vis. Comput., vol. 19, no. 1–2, pp. 87–96, 2001. 





[121] H. Wendland, “Piecewise polynomial, positive definite and compactly supported radial functions of minimal degree,” Adv. Computat. Math., vol. 4, no. 1, pp. 389–396, 1995. 





[122] H. Wendland, “Error estimates for interpolation by compactly supported radial basis functions of minimal degree,” J. Approximat. Theory, vol. 93, no. 2, pp. 258–272, 1998. 





[123] Z. Wu, “Compactly supported positive definite radial functions,” Adv. Computat. Math., vol. 4, no. 1, pp. 283–292, 1995. 





[124] M. D. Buhmann, “A new class of radial basis functions with compact support,” Math. Computat., vol. 70, no. 233, pp. 307–318, 2001. 





[125] G. K. Rohde, A. Aldroubi, and B. M. Dawant, “The adaptive bases algorithm for intensity-based nonrigid image registration,” IEEE Trans. Med. Imag., vol. 22, no. 11, pp. 1470–1479, Nov. 2003. 





[126] A. M. Siddiqui, A. Masood, and M. Saleem, “A locally constrained radial basis function for registration and warping of images,” Pattern Recognit. Lett., vol. 30, no. 4, pp. 377–390, 2009 





[127] A. Tristán-Vega and V. García-Pérez, “Comments on: A locally constrained radial basis function for registration and warping of images,” Pattern Recognit. Lett., vol. 32, no. 4, pp. 586–589, 2011. 





[128] S. Lowitzsch, “Approximation and interpolation employing sivergence-free radial basis functions with applications,” Ph.D. dissertation, Texas A&M Univ., College Station, 2002. 





[129] M. H. Davis, A. Khotanzad, D. P. Flamig, and S. E. Harms, “A physicsbased coordinate transformation for 3-D image matching,” IEEE Trans. Med. Imag., vol. 16, no. 3, pp. 317–328, Jun. 1997. 





[130] J. Kohlrausch, K. Rohr, and H. S. Stiehl, “A new class of elastic body splines for nonrigid registration of medical images,” J. Math. Imag. Vis., vol. 23, no. 3, pp. 253–280, 2005. 





[131] S. Wörz and K. Rohr, “Physics-based elastic registration using non-radial basis functions and including landmark localization uncertainties,” Comput. Vis. Image Understand., vol. 111, no. 3, pp. 263–274, 2008. 





[132] T. W. Sederberg and S. R. Parry, “Free-form deformation of solid geometric models,” SIGGRAPH Comput. Graph., vol. 20, no. 4, pp. 151–160, 1986. 





[133] W. M. Hsu, J. F. Hughes, and H. Kaufman, “Direct manipulation of free-form deformations,” SIGGRAPH Comput. Graph., vol. 26, no. 2, pp. 177–184, 1992. 





[134] J. Declerck, J. Feldmar, M. L. Goris, and F. Betting, “Automatic registration and alignment on a template ofcardiac stress and rest reoriented SPECT images,” IEEE Trans. Med. Imag., vol. 16, no. 6, pp. 727–737, Dec. 1997. 





[135] D. Rueckert, L. I. Sonoda, C. Hayes, D. L. G. Hill, M. O. Leach, and D. J. Hawkes, “Nonrigid registration using free-form deformations: Application to breast MR images,” IEEE Trans. Med. Imag., vol. 18, no. 8, pp. 712–721, Aug. 1999. 





[136] J. Kybic and M. Unser, “Fast parametric elastic image registration,” IEEE Trans. Image Process., vol. 12, no. 11, pp. 1427–1442, Nov. 2003. 





[137] M. Sdika, “A fast nonrigid image registration with constraints on the Jacobian using large scale constrained optimization,” IEEE Trans. Med. Imag., vol. 27, no. 2, pp. 271–281, Feb. 2008. 





[138] D. Rueckert, P. Aljabar, R. A. Heckemann, J. V. Hajnal, and A. Hammers, “Diffeomorphic registration using B-splines,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2006, pp. 702–709. 





[139] Y. Choi and S. Lee, “Injectivity conditions of 2d and 3d uniform cubic b-spline functions,” Graph. Models, vol. 62, no. 6, pp. 411–427, 2000. 





[140] J. Schnabel, D. Rueckert, M. Quist, J. M. Blackall, A. D. Castellano-Smith, T. Hartkens, G. P. Penney, W. A. Hall, H. Liu, C. L. Truwit, F. A. Gerritsen, D. L. G. Hill, and D. J. Hawkes, “A generic framework for non-rigid registration based on non-uniform multi-level free-form deformations,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2001, pp. 573–581. 





[141] J. Wang and T. Jiang, “Nonrigid registration of brain MRI using NURBS,” Pattern Recognit. Lett., vol. 28, no. 2, pp. 214–223, 2007. 





[142] W. Shi, X. Zhuang, L. Pizarro, W. Bai, H. Wang, K.-P. Tung, P. Edwards, and D. Rueckert, “Registration using sparse free-form deformations,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2012, pp. 659–66. 





[143] V. Noblet, C. Heinrich, F. Heitz, and J.-P. Armspach, “Symmetric nonrigid image registration: Application to average brain templates construction,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2008, pp. 897–904. 





[144] W. Feng, S. J. Reeves, T. S. Denney, Jr., S. Lloyd, L. Dell’Italia, and H. Gupta, “A new consistent image registration formulation with B-spline deformation model,” in Proc. Int. Symp. Biomed. Imag., 2009, pp. 2–5. 





[145] A. Sotiras and N. Paragios, “Discrete symmetric image registration,” in Proc. Int. Symp. Biomed. Imag., 2012, pp. 342–345. 





[146] K. K. Bhatia, J. V. Hajnal, B. K. Puri, A. D. Edwards, and D. Rueckert, “Consistent groupwise non-rigid registration for atlas construction,” in Proc. Int. Symp. Biomed. Imag., 2004, pp. 908–911. 





[147] S. K. Balci, P. Golland, M. Shenton, and W. M. Wells, III, “Free-form b-spline deformation model for groupwise registration,” in Proc. Stat. Registrat. Workshop: Med. Image Comput.Comput.-Assist. Intervent., 2007, pp. 23–30. 





[148] A. Sotiras, Y. Ou, B. Glocker, C. Davatzikos, and N. Paragios, “Simultaneous geometric-iconic registration,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2010, pp. 676–683. 





Authorized licensed use limited to: FUDAN UNIVERSITY. Downloaded on October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 





[149] C. T. Metz, S. Klein, M. Schaap, T. Van Walsum, and W. J. Niessen, “Nonrigid registration of dynamic medical imaging data using nd + t b-splines and a groupwise optimization approach,” Med. Image Anal., vol. 15, no. 2, pp. 238–249, 2011. 





[150] D. Perperidis, R. H. Mohiaddin, and D. Rueckert, “Spatio-temporal free-form registration of cardiac MR image sequences,” Med. Image Anal., vol. 9, no. 5, pp. 441–456, 2005. 





[151] M. J. Ledesma-Carbayo, J. Kybic, M. Desco, A. Santos, M. Sühling, P. Hunziker, and M. Unser, “Spatio-temporal nonrigid registration for ultrasound cardiac motion estimation,” IEEE Trans. Med. Imag., vol. 24, no. 9, pp. 1113–1126, Sep. 2005. 





[152] J. Vandemeulebroucke, S. Rit, J. Kybic, P. Clarysse, and D. Sarrut, “Spatiotemporal motion estimation for respiratory-correlated imaging of the lungs,” Med. Phys., vol. 38, no. 1, pp. 166–178, 2011. 





[153] J. Ashburner and K. J. Friston, “Nonlinear spatial normalization using basis functions,” Human Brain Mapp., vol. 7, no. 4, pp. 254–266, 1999. 





[154] Y. Amit, “A nonlinear variational problem for image matching,” SIAM J. Sci. Comput., vol. 15, no. 1, pp. 207–224, 1994. 





[155] Y.-T. Wu, T. Kanade, C.-C. Li, and J. Cohn, “Image registration using wavelet-based motion model,” Int. J. Comput. Vis., vol. 38, no. 2, pp. 129–152, 2000. 





[156] S. Gefen, O. Tretiak, and J. Nissanov, “Elastic 3-D alignment of rat brain histological images,” IEEE Trans. Med. Imag., vol. 22, no. 11, pp. 1480–1489, Nov. 2003. 





[157] O. Musse, F. Heitz, and J.-P. Armspach, “Topology preserving deformable image matching using constrained hierarchical parametric models,” IEEE Trans. Image Process., vol. 10, no. 7, pp. 1081–1093, Jul. 2001. 





[158] V. Noblet, C. Heinrich, F. Heitz, and J.-P. Armspach, “3-D deformable image registration: A topology preservation scheme based on hierarchical deformation models and interval analysis optimization,” IEEE Trans. Image Process., vol. 14, no. 5, pp. 553–566, May 2005. 





[159] V. Noblet, C. Heinrich, F. Heitz, and J.-P. Armspach, “Retrospective evaluation of a topology preserving non-rigid registration method,” Med. Image Anal., vol. 10, no. 3, pp. 366–384, 2006. 





[160] P. Cathier, “Iconic feature registration with sparse wavelet coefficients,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2006, pp. 694–701. 





[161] P. Hellier, C. Barillot, É. Mémin, and P. Pérez, “Hierarchical estimation of a dense deformation field for 3-D robust registration,” IEEE Trans. Med. Imag., vol. 20, no. 5, pp. 388–402, May 2001. 





[162] H. Zhang, P. A. Yushkevich, D. C. Alexander, and J. C. Gee, “Deformable registration of diffusion tensor MR images with explicit orientation optimization,” Med. Image Anal., vol. 10, no. 5, pp. 764–785, 2006. 





[163] A. Pitiot, E. Bardinet, P. M. Thompson, and G. Malandain, “Piecewise affine registration of biological images for volume reconstruction,” Med. Image Anal., vol. 10, no. 3, pp. 465–483, 2006. 





[164] O. Commowick, V. Arsigny, A. Isambert, J. Costa, F. Dhermain, F. Bidault, P.-Y. Bondiau, N. Ayache, and G. Malandain, “An efficient locally affine framework for the smooth registration of anatomical structures,” Med. Image Anal., vol. 12, no. 4, pp. 427–441, 2008. 





[165] T. F. Cootes, C. J. Twining, V. S. Petrović, K. O. Babalola, and C. J. Taylor, “Computing accurate correspondences across groups of images,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 32, no. 11, pp. 1994–2005, Nov. 2010. 





[166] C. Buerger, T. Schaeffter, and A. P. King, “Hierarchical adaptive local affine registration for fast and robust respiratory motion estimation, Med. Image Anal., vol. 15, no. 4, pp. 551–564, 2011. 





[167] R. Narayanan, J. A. Fessler, H. Park, and C. R. Meyer, “Diffeomorphic nonlinear transformations: A local parametric approach for image registration,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2005, pp. 174–185. 





[168] V. Arsigny, X. Pennec, and N. Ayache, “Polyrigid and polyaffine transformations: A novel geometrical tool to deal with non-rigid deformations—Application to the registration of histological slices,” Med. Image Anal., vol. 9, no. 6, pp. 507–523, 2005. 





[169] V. Arsigny, O. Commowick, N. Ayache, and X. Pennec, “A fast and log-euclidean polyaffine framework for locally linear registration,” J. Math. Imag. Vis., vol. 33, no. 2, pp. 222–238, 2009. 





[170] T. F. Cootes, C. J. Taylor, D. H. Cooper, and J. Graham, “Active shape models—Their training and application,” Comput. Vis. Image Understand., vol. 61, no. 1, pp. 38–59, 1995. 





[171] J. Wouters, E. D’Agostino, F. Maes, D. Vandermeulen, and P. Suetens, “Non-rigid brain image registration using a statistical deformation model,” in Proc. SPIE Med. Imag.: Image Process., 2006, pp. 614 411-1–614 411-8. 





[172] S. Tang, Y. Fan, G. Wu, M. Kim, and D. Shen, “Rabbit: Rapid alignment of brains by building intermediate templates,” NeuroImage, vol. 47, no. 4, pp. 1277–1287, 2009. 





[173] M. Kim, G. Wu, P.-T. Yap, and D. Shen, “A general fast registration framework by learning deformation-appearance correlation,” IEEE Trans. Image Process., vol. 21, no. 4, pp. 1823–1833, Apr. 2012. 





[174] D. Rueckert, A. F. Frangi, and J. A. Schnabel, “Automatic construction of 3-D statistical deformation models of the brain using nonrigid registration,” IEEE Trans. Med. Imag., vol. 22, no. 8, pp. 1014–1025, Aug. 2003. 





[175] D. Loeckx, F. Maes, D. Vandermeulen, and P. Suetens, “Temporal subtraction of thorax CR images using a statistical deformation model,” IEEE Trans. Med. Imag., vol. 22, no. 11, pp. 1490–1504, Nov. 2003. 





[176] S. Pszczolkowski, L. Pizarro, R. Guerrero, and D. Rueckert, “Nonrigid free-form registration using landmark-based statistical deformation models,” in Proc. SPIE Med. Imag.: Image Process., 2012, pp. 831 418-1–831 418-9. 





[177] B. Glocker, N. Komodakis, N. Navab, G. Tziritas, and N. Paragios, “Dense registration with deformation priors,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2009, pp. 540–551. 





[178] Z. Xue, D. Shen, and C. Davatzikos, “Statistical representation of highdimensional deformation fields with application to statistically constrained 3d warping,” Med. Image Anal., vol. 10, no. 5, pp. 740–751, 2006. 





[179] Z. Xue and D. Shen, “Statistically-constrained deformable registration of MR brain images,” in Proc. Int. Symp. Biomed. Imag., 2007, pp. 25–28. 





[180] C. C. Brun, N. Leporé, X. Pennec, Y.-Y. Chou, A. D. Lee, G. De Zubicaray, K. L. McMahon, M. J. Wright, J. C. Gee, and P. M. Thompson, “A nonconservative lagrangian framework for statistical fluid registration—Safira,” IEEE Trans. Med. Imag., vol. 30, no. 2, pp. 184–202, Feb. 2011. 





[181] H. Lester, S. Arridge, K. Jansons, L. Lemieux, J. Hajnal, and A. Oatridge, “Non-linear registration with the variable viscosity fluid algorithm,” in Proc. Int. Conf. Inf. Process. Med. Imag., 1999, pp. 238–251. 





[182] O. Commowick, R. Stefanescu, P. Fillard, V. Arsigny, N. Ayache, X. Pennec, and G. Malandain, “Incorporating statistical measures of anatomical variability in atlas-to-subject registration for conformal brain radiotherapy,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2005, pp. 927–934. 





[183] B. T. T. Yeo, M. R. Sabuncu, T. Vercauteren, D. J. Holt, K. Amunts, K. Zilles, P. Golland, and B. Fischl, “Learning task-optimal registration cost functions for localizing cytoarchitecture and function in the cerebral cortex,” IEEE Trans. Med. Imag., vol. 29, no. 7, pp. 1424–1441, Jul. 2010. 





[184] O. Clatz, M. Sermesant, P.-Y. Bondiau, H. Delingette, S. K. Warfield, G. Malandain, and N. Ayache, “Realistic simulation of the 3-d growth of brain tumors in MR images coupling diffusion with biomechanical deformation,” IEEE Transactions on Medical Imaging, vol. 24, no. 10, pp. 1334–1346, Oct. 2005. 





[185] C. Hogea, G. Biros, F. Abraham, and C. Davatzikos, “A robust framework for soft tissue simulations with application to modeling brain tumor mass effect in 3d MR images,” Phys. Med. Biol., no. 23, pp. 6893–6908, 2007. 





[186] C. Hogea, C. Davatzikos, and G. Biros, “An image-driven parameter estimation problem for a reaction-diffusion glioma growth model with mass effects,” J. Math. Biol., vol. 56, no. 6, pp. 793–825, 2008. 





[187] E. Konukoglu, O. Clatz, B. H. Menze, B. Stieltjes, M.-A. Weber, E. Mandonnet, H. Delingette, and N. Ayache, “Image guided personalization of reaction-diffusion type tumor growth models using modified anisotropic eikonal equations,” IEEE Trans. Med. Imag., vol. 29, no. 1, pp. 77–95, Jan. 2010. 





[188] S. K. Kyriacou, C. Davatzikos, J. S. Zinreich, and N. R. Bryan, “Nonlinear elastic registration of brain images with tumor pathology using a biomechanical model,” IEEE Trans. Med. Imag., vol. 18, no. 7, pp. 580–592, Jul. 1999. 





[189] M. B. Cuadra, C. Pollo, A. Bardera, O. Cuisenaire, J.-G. Villemure, and J.-P. Thiran, “Atlas-based segmentation of pathological MR brain images using a model of lesion growth,” IEEE Trans. Med. Imag., vol. 23, no. 10, pp. 1301–1314, Oct. 2004. 





[190] M. Bach Cuadra, M. De Craene, V. Duay, B. Macq, C. Pollo, and J.-P. Thiran, “Dense deformation field estimation for atlas-based segmentation of pathological MR brain images,” Comput. Methods Programs Biomed., vol. 84, no. 2–3, pp. 66–75, 2006. 





[191] G. Hermosillo, C. Chefd’Hotel, and O. Faugeras, “Variational methods for multimodal image matching,” Int. J. Comput. Vis., vol. 50, no. 3, pp. 329–343, 2002. 





[192] K. A. Ganser, H. Dickhaus, R. Metzner, and C. R. Wirtz, “A deformable digital brain atlas system according to talairach and tournoux,” Med. Image Anal., vol. 8, no. 1, pp. 3–22, 2004. 





[193] W. L. Nowinski and D. Belov, “Toward atlas-assisted automatic interpretation of MRI morphological brain scans in the presence of tumor,” Acad. Radiol., vol. 12, no. 8, pp. 1049–1057, 2005. 





[194] A. Mohamed, E. I. Zacharaki, D. Shen, and C. Davatzikos, “Deformable registration of brain tumor images via a statistical model of tumor-induced deformation,” Med. Image Anal., vol. 10, no. 5, pp. 752–763, 2006. 





[195] E. I. Zacharaki, D. Shen, S.-K. Lee, and C. Davatzikos, “Orbit: A multiresolution framework for deformable registration of brain tumor images,” IEEE Trans. Med. Imag., vol. 27, no. 8, pp. 1003–1017, Aug. 2008. 





[196] E. I. Zacharaki, C. S. Hogea, D. Shen, G. Biros, and C. Davatzikos, “Non-diffeomorphic registration of brain tumor images by simulating tissue loss and tumor growth,” NeuroImage, vol. 46, no. 3, pp. 762–774, 2009. 





[197] A. Gooya, G. Biros, and C. Davatzikos, “Deformable registration of glioma images using EM algorithm and diffusion reaction modeling,” IEEE Trans. Med. Imag., vol. 30, no. 2, pp. 375–390, Feb. 2011. 





[198] F. S. Azar, D. N. Metaxas, and M. D. Schnall, “A deformable finite element model ofthe breast for predicting mechanical deformations under external perturbations,” Acad. Radiol., vol. 8, no. 10, pp. 965–975, 2001. 





[199] N. V. Ruiter, T.-O. Müller, R. Stotzka, H. Gemmeke, J. R. Reichenbach, and W. A. Kaiser, “Automatic image matching for breast cancer diagnostics by a 3d deformation model of the mamma,” Biomedizinische Technik/Biomed. Eng., vol. 47, no. s1b, pp. 644–647, 2002. 





[200] A. P. del Palomar, B. Calvo, J. Herrero, J. López, and M. Doblaré, “A finite element model to accurately predict real deformations of the breast,” Med. Eng. Phys., vol. 30, no. 9, pp. 1089–1097, 2008. 





[201] J. A. Schnabel, C. Tanner, A. D. Castellano-Smith, A. Degenhard, M. O. Leach, D. R. Hose, D. L. G. Hill, and D. J. Hawkes, “Validation of nonrigid image registration using finite-element methods: Application to breast MR images,” IEEE Trans. Med. Imag., vol. 22, no. 2, pp. 238–247, 2003. 





[202] F. J. Richard, P. R. Bakic, and A. D. Maidment, “Mammogram registration: A phantom-based evaluation of compressed breast thickness variation effects,” IEEE Trans. Med. Imag., vol. 25, no. 2, pp. 188–197, 2006. 





[203] J. H. Hipwell, C. Tanner, W. R. Crum, J. A. Schnabel, and D. J. Hawkes, “A new validation method for x-ray mammogram registration algorithms using a projection model of breast x-ray compression,” IEEE Trans. Med. Imag., vol. 26, no. 9, pp. 1190–1200, Sep. 2007. 





[204] V. Rajagopal, A. Lee, J.-H. Chung, R. Warren, R. Highnam, P. Nielsen, and M. Nash, “Towards tracking breast cancer across medical images using subject-specific biomechanical models,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2007, pp. 651–658. 





[205] A. Lee, J. Schnabel, V. Rajagopal, P. Nielsen, and M. Nash, “Breast image registration by combining finite elements and free-form deformations,” in Workshop Digital Mammogr., 2010, pp. 736–743. 





[206] T. Carter, C. Tanner, N. Beechey-Newman, D. Barratt, and D. Hawkes, “MR navigated breast surgery: method and initial clinical experience,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2008, pp. 356–363. 





[207] L. Han, J. Hipwell, T. Mertzanidou, T. Carter, M. Modat, S. Ourselin, and D. Hawkes, “A hybrid FEM-based method for aligning prone and supine images for image guided breast surgery,” in Proc. Int. Symp. Biomed. Imag., 2011, pp. 1239–1242. 





[208] A. Samani, J. Bishop, M. J. Yaffe, and D. B. Plewes, “Biomechanical 3-d finite element modeling ofthe human breast using MRI data,” IEEE Trans. Med. Imag., vol. 20, no. 4, pp. 271–279, Apr. 2001. 





[209] P. Pathmanathan, D. J. Gavaghan, J. P. Whiteley, S. J. Chapman, and J. M. Brady, “Predicting tumor location by modeling the deformation of the breast,” IEEE Trans. Biomed. Eng., vol. 55, no. 10, pp. 2471–2480, Oct. 2008. 





[210] N. V. Ruiter, R. Stotzka, T.-O. Müller, H. Gemmeke, J. R. Reichenbach, and W. A. Kaiser, “Model-based registration of x-ray mammograms and MR images of the female breast,” IEEE Trans. Nucl. Sci., vol. 53, no. 1, pp. 204–211, Feb. 2006. 





[211] J. Chung, V. Rajagopal, P. Nielsen, and M. Nash, “A biomechanical model of mammographic compressions,” Biomechan. Model. Mechanobiol., vol. 7, no. 1, pp. 43–52, 2008. 





[212] A. L. Kellner, T. R. Nelson, L. I. Cerviño, and J. M. Boone, “Simulation ofmechanical compression ofbreast tissue,” IEEE Trans. Biomed. Eng., vol. 54, no. 10, pp. 1885–1891, Oct. 2007. 





[213] J. J. Ou, R. E. Ong, T. E. Yankeelov, and M. I. Miga, “Evaluation of 3d modality-independent elastography for breast imaging: A simulation study,” Phys. Med. Biol., vol. 53, no. 1, pp. 147–163, 2008. 





[214] C. Tanner, M. White, D. J. Hawkes, G. Salvatore, D. Michael, and M. A. Hall-Craggs, “Large breast compressions: Observations and evaluation of simulations,” Med. Phys., vol. 38, no. 2, pp. 682–690, 2011. 





[215] L. Han, J. H. Hipwell, C. Tanner, Z. Taylor, T. Mertzanidou, J. Cardoso, S. Ourselin, and D. J. Hawkes, “Development of patient-specific biomechanical models for predicting large breast deformation,” Phys. Med. Biol., vol. 57, no. 2, pp. 455–472, 2012. 





[216] A. Bharatha, M. Hirose, N. Hata, S. K. Warfield, M. Ferrant, K. H. Zou, E. Suarez-Santana, J. Ruiz-Alzola, A. D’Amico, R. A. Cormack, R. Kikinis, F. A. Jolesz, and C. M. C. Tempany, “Evaluation of three-dimensional finite element-based deformable registration of preand intraoperative prostate imaging,” Med. Phys., vol. 28, no. 12, pp. 2551–2560, 2001. 





[217] J. M. Hensel, C. Ménard, P. W. Chung, M. F. Milosevic, A. Kirilova, J. L. Moseley, M. A. Haider, and K. K. Brock, “Development of multiorgan finite element-based prostate deformation model enabling registration of endorectal coil magnetic resonance imaging for radiotherapy planning,” Int. J. Radiat. Oncol. Biol. Phys., vol. 68, no. 5, pp. 1522–1528, 2007. 





[218] A. Mohamed, C. Davatzikos, and R. Taylor, “A combined statistical and biomechanical model for estimation of intra-operative prostate deformation,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2002, pp. 452–460. 





[219] R. Alterovitz, K. Goldberg, J. Pouliot, I.-C. J. Hsu, Y. Kim, S. M. Noworolski, and J. Kurhanewicz, “Registration of MR prostate images with biomechanical modeling and nonlinear parameter estimation,” Med. Phys., vol. 33, no. 2, pp. 446–454, 2006. 





[220] J. R. Crouch, S. M. Pizer, E. L. Chaney, Y.-C. Hu, G. S. Mageras, and M. Zaider, “Automated finite-element analysis for deformable registration of prostate images,” IEEE Trans. Med. Imag., vol. 26, no. 10, pp. 1379–1390, Oct. 2007. 





[221] X. Papademetris, A. J. Sinusas, D. P. Dione, R. T. Constable, and J. S. Duncan, “Estimation of 3-d left ventricular deformation from medical images using biomechanical models,” IEEE Trans. Med. Imag., vol. 21, no. 7, pp. 786–800, Jul. 2002. 





[222] M. Sermesant, C. Forest, X. Pennec, H. Delingette, and N. Ayache, “Deformable biomechanical models: Application to 4d cardiac image analysis,” Med. Image Anal., vol. 7, no. 4, pp. 475–488, 2003. 





[223] A. I. Veress, G. T. Gullberg, and J. A. Weiss, “Measurement ofstrain in the left ventricle during diastole with cine-MRI and deformable image registration,” J. Biomechan. Eng., vol. 127, pp. 1195–1207, 2005. 





[224] P. Moireau, D. Chapelle, and P. L. Tallec, “Joint state and parameter estimation for distributed mechanical systems,” Comput. Methods Appl. Mechan. Eng., vol. 197, no. 6–8, pp. 659–677, 2008. 





[225] N. S. Phatak, S. A. Maas, A. I. Veress, N. A. Pack, E. V. Di Bella, and J. A. Weiss, “Strain measurement in the left ventricle during systole with deformable image registration,” Med. Image Anal., vol. 13, no. 2, pp. 354–361, 2009. 





[226] H. Sundar, C. Davatzikos, and G. Biros, “Biomechanically-constrained 4d estimation of myocardial motion,” in Proc. Int. Conf. Med. Image Comput.Comput.-Assist. Intervent., 2009, pp. 257–265. 





[227] O. Škrinjar, A. Nabavi, and J. Duncan, “Model-driven brain shift compensation,” Med. Image Anal., vol. 6, no. 4, pp. 361–373, 2002. 





[228] R. Werner, J. Ehrhardt, R. Schmidt, and H. Handels, “Patient-specific finite element modeling of respiratory lung motion using 4d CT image data,” Med. Phys., vol. 36, no. 5, pp. 1500–1511, 2009. 





[229] A. Al-Mayah, J. Moseley, and K. K. Brock, “Contact surface and material nonlinearity modeling of human lungs,” Phys. Med. Biol., vol. 53, no. 1, pp. 305–317, 2008. 





[230] E. Haber and J. Modersitzki, “Image registration with guaranteed displacement regularity,” Int. J. Comput. Vis., vol. 71, no. 3, pp. 361–372, 2007. 





[231] S. Y. Chun and J. A. Fessler, “Regularized methods for topology-preserving smooth nonrigid image registration using b-spline basis,” in Proc. Int. Symp. Biomed. Imag., 2008, pp. 1099–1102. 





[232] C. Tanner, J. A. Schnabel, D. Chung, M. J. Clarkson, D. Rueckert, D. L. G. Hill, and D. J. Hawkes, “Volume and shape preservation of enhancing lesions when applying non-rigid registration to a time series of contrast enhancing MR breast images,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2000, pp. 327–337. 





[233] W. H. Greene, S. Chelikani, K. Purushothaman, J. P. S. Knisely, Z. Chen, X. Papademetris, L. H. Staib, and J. S. Duncan, “Constrained non-rigid registration for use in image-guided adaptive radiotherapy,” Med. Image Anal., vol. 13, no. 5, pp. 809–817, 2009. 





Authorized licensed use limited to: FUDAN UNIVERSITY. Downloaded on October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 





[234] T. Rohlfing, C. R. Maurer, Jr., D. A. Bluemke, and M. A. Jacobs, “Volume-preserving nonrigid registration of MR breast images using free-form deformation with an incompressibility constraint,” IEEE Trans. Med. Imag., vol. 22, no. 6, pp. 730–741, Jun. 2003. 





[235] E. Haber and J. Modersitzki, “Numerical methods for volume preserving image registration,” Inverse Problems, vol. 20, no. 5, pp. 1621–1638, 2004. 





[236] A. Bistoquet, J. Oshinski, and O. Škrinjar, “Myocardial deformation recovery from cine MRI using a nearly incompressible biventricular model,” Med. Image Anal., vol. 12, no. 1, pp. 69–85, 2008. 





[237] J. Dauguet, A.-S. Herard, J. Declerck, and T. Delzescaux, “Locally constrained cubic b-spline deformations to control volume variations,” in Proc. Int. Symp. Biomed. Imag., 2009, pp. 983–986. 





[238] D. Loeckx, F. Maes, D. Vandermeulen, and P. Suetens, “Nonrigid image registration using free-form deformations with a local rigidity constraint,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2004, pp. 639–646. 





[239] M. Staring, S. Klein, and J. P. W. Pluim, “A rigidity penalty term for nonrigid registration,” Med. Phys., vol. 34, no. 11, pp. 4098–4108, 2007. 





[240] J. Modersitzki, “Flirt with rigidity-image registration with a local nonrigidity penalty,” Int. J. Comput. Vis., vol. 76, no. 2, pp. 153–163, 2008. 





[241] C. V. Stewart, C.-L. Tsai, and B. Roysam, “The dual-bootstrap iterative closest point algorithm with application to retinal image registration,” IEEE Trans. Med. Imag., vol. 22, no. 11, pp. 1379–1394, Nov. 2003. 





[242] J. M. Fitzpatrick, J. B. West, and C. R. Maurer, Jr., “Predicting error in rigid-body point-based registration,” IEEE Trans. Med. Imag., vol. 17, no. 5, pp. 694–702, Oct. 1998. 





[243] D. Tomazevic, B. Likar, T. Slivnik, and F. Pernus, “3-d/2-d registration of CT and MR to x-ray images,” IEEE Trans. Med. Imag., vol. 22, no. 11, pp. 1407–1416, Nov. 2003. 





[244] H. Chui and A. Rangarajan, “A new point matching algorithm for nonrigid registration,” Comput. Vis. Image Understand., vol. 89, no. 2–3, pp. 114–141, 2003. 





[245] C. Harris and M. Stephens, “A combined corner and edge detector,” in Proc. Alvey Vis. Conf., 1988, pp. 147–151. 





[246] J. Shi and C. Tomasi, “Good features to track,” in Proc. Int. Conf. Comput. Vis. Pattern Recognit., 1994, pp. 593–600. 





[247] B. Triggs, “Detecting keypoints with stable position, orientation, and scale under illumination changes,” in Proc. Eur. Conf. Comput. Vis., 2004, pp. 100–113. 





[248] K. Mikolajczyk and C. Schmid, “Scale & affine invariant interest point detectors,” Int. J. Comput. Vis., vol. 60, no. 1, pp. 63–86, 2004. 





[249] K. Mikolajczyk, T. Tuytelaars, C. Schmid, A. Zisserman, J. Matas, F. Schaffalitzky, T. Kadir, and L. V. Gool, “A comparison of affine region detectors,” Int. J. Comput. Vis., vol. 65, no. 1–2, pp. 43–72, 2005. 





[250] C. Schmid, R. Mohr, and C. Bauckhage, “Evaluation of interest point detectors,” Int. J. Comput. Vis., vol. 37, no. 2, pp. 151–172, 2000. 





[251] F. Mokhtarian and F. Mohanna, “Performance evaluation ofcorner detectors using consistency and accuracy measures,” Comput. Vis. Image Understand., vol. 102, no. 1, pp. 81–94, 2006. 





[252] T. Lindeberg, “Feature detection with automatic scale selection,” Int. J. Comput. Vis., vol. 30, no. 2, pp. 79–116, 1998. 





[253] T. Kadir and M. Brady, “Saliency, scale and image description,” Int. J. Comput. Vis., vol. 45, no. 2, pp. 83–105, 2001. 





[254] J. Matas, O. Chum, M. Urban, and T. Pajdla, “Robust wide-baseline stereo from maximally stable extremal regions,” Image Vis. Comput., vol. 22, no. 10, pp. 761–767, 2004. 





[255] D. G. Lowe, “Distinctive image features from scale-invariant keypoints,” Int. J. Comput. Vis., vol. 60, no. 2, pp. 91–110, 2004. 





[256] Y. Ke and R. Sukthankar, “PCA-sift: A more distinctive representation for local image descriptors,” in Proc. Int. Conf. Comput. Vis. Pattern Recognit., 2004, pp. 506–513. 





[257] K. Mikolajczyk and C. Schmid, “A performance evaluation of local descriptors,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 27, no. 10, pp. 1615–1630, Oct. 2005. 





[258] H. Bay, A. Ess, T. Tuytelaars, and L. Van Gool, “Speeded-up robust features (SURF),” Comput. Vis. Image Understand., vol. 110, no. 3, pp. 346–359, 2008. 





[259] J.-M. Morel and G. Yu, “Asift: A new framework for fully affine invariant image comparison,” SIAM J. Imag. Sci., vol. 2, no. 2, pp. 438–469, 2009. 





[260] L. Juan and O. Gwun, “A comparison of sift, PCA-sift and surf,” Int. J. Image Process., vol. 3, no. 5, pp. 143–152, 2009. 





[261] A. Gil, O. M. Mozos, M. Ballesta, and O. Reinoso, “A comparative evaluation of interest point detectors and local descriptors for visual SLAM,” Mach. Vis. Appl., vol. 21, no. 6, pp. 905–920, 2010. 





[262] W. Cheung and G. Hamarneh, “n-SIFT: N-dimensional scale invariant feature transform,” IEEE Trans. Image Process., vol. 18, no. 9, pp. 2012–2021, Sep. 2009. 





[263] D. Ni, Y. Qu, X. Yang, Y. Chui, T.-T. Wong, S. Ho, and P. Heng, “Volumetric ultrasound panorama based on 3d sift,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2008, pp. 52–60. 





[264] S. Allaire, J. J. Kim, S. L. Breen, D. A. Jaffray, and V. Pekar, “Full orientation invariance and improved feature selectivity of 3d sift with application to medical image analysis,” in Comput. Vis. Pattern Recognit. Workshop, 2008, pp. 1–8. 





[265] G. Flitton, T. P. Breckon, and N. Megherbi, “Object recognition using 3d sift in complex CT volumes,” in Proc. Br. Mach. Vis. Conf., 2010, pp. 11.1–11.12. 





[266] M. Niemeijer, M. K. Garvin, K. Lee, B. van Ginneken, M. D. Abrámoff, and M. Sonka, “Registration of 3d spectral OCT volumes using 3d sift feature point matching,” in Proc. SPIE Med. Imag.: Image Process., 2009, pp. 72 591I-1–72 591I-8. 





[267] X. Han, “Feature-constrained nonlinear registration of lung CR images,” in Med. Image Anal. Clinic: A Grand Challenge, 2010, pp. 63–72. 





[268] J. Yang, J. P. Williams, Y. Sun, R. S. Blum, and C. Xu, “A robust hybrid method for nonrigid image registration,” Pattern Recognit., vol. 44, no. 4, pp. 764–776, 2011. 





[269] M. Toews and W. M. W. III, “Efficient and robust model-to-image alignment using 3d scale-invariant features,” Medical Image Anal., 2012. 





[270] X. Pennec, N. Ayache, and J.-P. Thirion, “Landmark-based registration using features identified through differential geometry,” in Handbook ofMedical Imaging—Processing and Analysis. New York: Elsevier, 2000, pp. 499–513. 





[271] P. Cachier, J.-F. Mangin, X. Pennec, D. Rivière, D. Papadopoulos-Orfanos, J. Régis, and N. Ayache, “Multisubject non-rigid registration of brain MRI using intensity and geometric features,” in Proc. Int. Conf. Medical Image Comput. Comput.-Assist. Intervent., 2001, pp. 734–742. 





[272] P. Hellier and C. Barillot, “Coupling dense and landmark-based approaches for nonrigid registration,” IEEE Trans. Med. Imag., vol. 22, no. 2, pp. 217–227, Feb. 2003. 





[273] H. Chui, L. Win, R. Schultz, J. S. Duncan, and A. Rangarajan, “A unified non-rigid feature registration method for brain mapping,” Med. Image Anal., vol. 7, no. 2, pp. 113–130, 2003. 





[274] T. Liu, D. Shen, and C. Davatzikos, “Deformable registration of cortical structures via hybrid volumetric and surface warping,” NeuroImage, vol. 22, no. 4, pp. 1790–1801, 2004. 





[275] A. Qiu and M. I. Miller, “Cortical hemisphere registration via large deformation diffeomorphic metric curve mapping,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2007, pp. 186–193. 





[276] A. Can, C. V. Stewart, B. Roysam, and H. L. Tanenbaum, “A featurebased, robust, hierarchical algorithm for registering pairs of images of the curved human retina,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 24, no. 3, pp. 347–364, Mar. 2002. 





[277] I. Reinertsen, M. Descoteaux, K. Siddiqi, and D. L. Collins, “Validation of vessel-based registration for correction of brain shift,” Med. Image Anal., vol. 11, no. 4, pp. 374–388, 2007. 





[278] C. Xiao, M. Staring, D. Shamonin, J. H. C. Reiber, J. Stolk, and B. C. Stoel, “A strain energy filter for 3D vessel enhancement with application to pulmonary CT images,” Med. Image Anal., vol. 15, no. 1, pp. 112–124, 2011. 





[279] “Comparison of vesselness functions for multiscale analysis of the liver vasculature,” in Proc. Int. Conf. Inf. Technol. Appl. Biomed., 2010, pp. 1–5. 





[280] Y. Sato, S. Nakajima, N. Shiraga, H. Atsumi, S. Yoshida, T. Koller, G. Gerig, and R. Kikinis, “Three-dimensional multi-scale line filter for segmentation and visualization of curvilinear structures in medical images,” Med. Image Anal., vol. 2, no. 2, pp. 143–168, 1998. 





[281] A. F. Frangi, W. J. Niessen, K. L. Vincken, and M. A. Viergever, “Multiscale vessel enhancement filtering,” in Proc. Int. Conf. Medical Image Comput. Comput.-Assist. Intervent., 1998, pp. 130–137. 





[282] C. Cañero and P. Radeva, “Vesselness enhancement diffusion,” Pattern Recognit. Lett., vol. 24, no. 16, pp. 3141–3151, 2003. 





[283] R. Manniesing, M. A. Viergever, and W. J. Niessen, “Vessel enhancing diffusion: A scale space representation of vessel structures,” Med. Image Anal., vol. 10, no. 6, pp. 815–825, 2006. 





[284] J. M. Fitzpatrick and J. B. West, “The distribution of target registration error in rigid-body point-based registration,” IEEE Trans. Med. Imag., vol. 20, no. 9, pp. 917–927, Sep. 2001. 





Authorized licensed use limited to: FUDAN UNIVERSITY. Downloaded on October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 





[285] A. D. Wiles, A. Likholyot, D. D. Frantz, and T. M. Peters, “A statistical model for point-based target registration error with anisotropic fiducial localizer error,” IEEE Trans. Med. Imag., vol. 27, no. 3, pp. 378–390, Mar. 2008. 





[286] M. H. Moghari and P. Abolmaesumi, “Distribution of fiducial registration error in rigid-body point-based registration,” IEEE Trans. Med. Imag., vol. 28, no. 11, pp. 1791–1801, Nov. 2009. 





[287] M. Leordeanu and M. Hebert, “A spectral technique for correspondence problems using pairwise constraints,” in Proc. Int. Conf. Comput. Vis., 2005, pp. 1482–1489. 





[288] A. C. Berg, T. L. Berg, and J. Malik, “Shape matching and object recognition using low distortion correspondences,” in Proc. Int. Conf. Comput. Vis. Pattern Recognit., 2005, pp. 26–33. 





[289] L. Torresani, V. Kolmogorov, and C. Rother, “Feature correspondence via graph matching: Models and global optimization,” in Proc. Eur. Conf. Comput. Vis., 2008, pp. 596–609. 





[290] O. Duchenne, F. Bach, I.-S. Kweon, and J. Ponce, “A tensor-based algorithm for high-order graph matching,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 33, no. 12, pp. 2383–2395, Dec. 2011. 





[291] R. Zass and A. Shashua, “Probabilistic graph and hypergraph matching,” in Proc. Int. Conf. Comput. Vis. Pattern Recognit., 2008, pp. 1–8. 





[292] C. Wang, O. Teboul, F. Michel, S. Essafi, and N. Paragios, “3D knowledge-based segmentation using pose-invariant higher-order graphs,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2010, pp. 189–196. 





[293] N. Komodakis, N. Paragios, and G. Tziritas, “MRF energy minimization and beyond via dual decomposition,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 33, no. 3, pp. 531–552, Mar. 2011. 





[294] C. Goodall, “Procrustes methods in the statistical analysis ofshape,” J. R. Stat. Soc. Series B (Methodol.), vol. 53, no. 2, pp. 285–339, 1991. 





[295] T. F. Cootes and C. J. Taylor, “A mixture model for representing shape variation,” Image Vis. Comput., vol. 17, no. 8, pp. 567–573, 1999. 





[296] N. Duta, A. K. Jain, and M.-P. Dubuisson-Jolly, “Automatic construction of2D shape models,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 23, no. 5, pp. 433–446, May 2001. 





[297] H. Guo, A. Rangarajan, and S. C. Joshi, “Diffeomorphic point matching,” in Handbook of Mathematical Models in Computer Vision. New York: Springer Verlag, 2006, pp. 205–219. 





[298] Y. Tsin and T. Kanade, “A correlation-based approach to robust point set registration,” in Proc. Eur. Conf. Comput. Vis., 2004, pp. 558–569. 





[299] M. Singh, A. Himanshu, and N. Ahuja, “Robust registration and tracking using kernel density correlation,” in Comput. Vis. Pattern Recognit. Workshop, 2004, p. 174. 





[300] B. Jian and B. Vemuri, “Robust point set registration using Gaussian mixture models,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 33, no. 8, pp. 1633–1645, Aug. 2011. 





[301] A. Myronenko and X. Song, “Point set registration: Coherent point drift,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 32, no. 12, pp. 2262–2275, Dec. 2010. 





[302] A. S. Roy, A. Gopinath, and A. Rangarajan, “Deformable density matching for 3D non-rigid registration of shapes,” in Proc. Int Conf. Med. Image Comput. Comput.-Assist. Intervent., 2007, pp. 942–949. 





[303] F. Wang, B. C. Vemuri, A. Rangarajan, and S. J. Eisenschenk, “Simultaneous nonrigid registration of multiple point sets and atlas construction,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 30, no. 11, pp. 2011–2022, Nov. 2008. 





[304] F. Wang, B. Vemuri, and T. Syeda-Mahmood, “Generalized L2-divergence and its application to shape alignment,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2009, pp. 227–238. 





[305] N. J. Tustison, S. P. Awate, G. Song, T. S. Cook, and J. C. Gee, “Point set registration using Havrda-Charvat-Tsallis entropy measures,” IEEE Trans. Med. Imag., vol. 30, no. 2, pp. 451–460, Feb. 2011. 





[306] N. Paragios, M. Rousson, and V. Ramesh, “Non-rigid registration using distance functions,” Comput. Vis. Image Understand., vol. 89, no. 2–3, pp. 142–165, 2003. 





[307] X. Huang, N. Paragios, and D. N. Metaxas, “Shape registration in implicit spaces using information theory and free form deformations,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 28, no. 8, pp. 1303–1318, Aug. 2006. 





[308] M. Savinaud, N. Paragios, and S. Maitrejean, “Motion-based enhancement of optical imaging,” in Proc. Int. Symp. Biomed. Imag., 2009, pp. 738–741. 





[309] V. Caselles, R. Kimmel, and G. Sapiro, “Geodesic active contours,” Int. J. Comput. Vis., vol. 22, no. 1, pp. 61–79, 1997. 





[310] P. J. Besl and N. D. McKay, “A method for registration of 3-D shapes,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 14, no. 2, pp. 239–256, Feb. 1992. 





[311] S. Rusinkiewicz and M. Levoy, “Efficient variants of the ICP algorithm,” in Proc. Int. Conf. 3-D Digital Imag. Model., 2001, pp. 145–152. 





[312] Y. Liu, “Improving ICP with easy implementation for free-form surface matching,” Pattern Recognit., vol. 37, no. 2, pp. 211–226, 2004. 





[313] H. Pottmann, Q.-X. Huang, Y.-L. Yang, and S.-M. Hu, “Geometry and convergence analysis of algorithms for registration of 3d shapes,” Int. J. Comput. Vis., vol. 67, no. 3, pp. 277–296, 2006. 





[314] G. Penney, P. Edwards, A. King, J. Blackall, P. Batchelor, and D. Hawkes, “A stochastic iterative closest point algorithm (stochastICP),” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2001, pp. 762–769. 





[315] S. Granger and X. Pennec, “Multi-scale EM-ICP: A fast and robust approach for surface registration,” in Proc. Eur. Conf. Comput. Vis., 2002, pp. 69–73. 





[316] G. C. Sharp, S. W. Lee, and D. K. Wehe, “ICP registration using invariant features,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 24, no. 1, pp. 90–102, Jan. 2002. 





[317] R. Estépar, A. Brun, and C.-F. Westin, “Robust generalized total least squares iterative closest point registration,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2004, pp. 234–241. 





[318] L. Maier-Hein, A. M. Franz, T. R. dos Santos, M. Schmidt, M. Fangerau, H. Meinzer, and J. M. Fitzpatrick, “Convergent iterative closest-point algorithm to accomodate anisotropic and inhomogenous localization error,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 34, no. 8, pp. 1520–1532, Aug. 2012. 





[319] J. Kim and J. A. Fessler, “Intensity-based image registration using robust correlation coefficients,” IEEE Trans. Med. Imag., vol. 23, no. 11, pp. 1430–1444, Nov. 2004. 





[320] Z. Xue, D. Shen, and C. Davatzikos, “Determining correspondence in 3-D MR brain images using attribute vectors as morphological signatures of voxels,” IEEE Trans. Med. Imag., vol. 23, no. 10, pp. 1276–1291, Oct. 2004. 





[321] D. Shen, “Image registration by local histogram matching,” Pattern Recognit., vol. 40, no. 4, pp. 1161–1172, 2007. 





[322] G. Wu, F. Qi, and D. Shen, “Learning-based deformable registration of MR brain images,” IEEE Trans. Med. Imag., vol. 25, no. 9, pp. 1145–1157, Sep. 2006. 





[323] Y. Ou, A. Sotiras, N. Paragios, and C. Davatzikos, “DRAMMS: Deformable registration via attribute matching and mutual-saliency weighting,” Med. Image Anal., vol. 15, no. 4, pp. 622–639, 2011. 





[324] J. Liu, B. C. Vemuri, and J. L. Marroquin, “Local frequency representations for robust multimodal image registration,” IEEE Trans. Medical Imag., vol. 21, no. 5, pp. 462–469, May 2002. 





[325] S. Liao and A. C. S. Chung, “Feature based nonrigid brain MR image registration with symmetric alpha stable filters,” IEEE Trans. Med. Imag., vol. 29, no. 1, pp. 106–119, Jan. 2010. 





[326] S. Liao and A. C. S. Chung, “Non-rigid brain MR image registration using uniform spherical region descriptor,” IEEE Trans. Image Process., vol. 21, no. 1, pp. 157–169, Jan. 2012. 





[327] A. Myronenko and X. Song, “Intensity-based image registration by minimizing residual complexity,” IEEE Trans. Med. Imag., vol. 29, no. 11, pp. 1882–1891, Nov. 2010. 





[328] W. M. Wells III, P. Viola, H. Atsumi, S. Nakajima, and R. Kikinis, “Multi-modal volume registration by maximization of mutual information,” Med. Image Anal., vol. 1, no. 1, pp. 35–51, 1996. 





[329] P. Viola and W. M. Wells III, “Alignment by maximization of mutual information,” Int. J. Comput. Vis., vol. 24, no. 2, pp. 137–154, 1997. 





[330] A. Collignon, F. Maes, D. Delaere, D. Vandermeulen, P. Suetens, and G. Marchal, “Automated multi-modality image registration based on information theory,” in Proc. Int. Conf. Inf. Process. Med. Imag., 1995, pp. 263–274. 





[331] F. Maes, A. Collignon, D. Vandermeulen, G. Marchal, and P. Suetens, “Multimodality image registration by maximization of mutual information,” IEEE Trans. Med. Imag., vol. 16, no. 2, pp. 187–198, Apr. 1997. 





[332] J. P. W. Pluim, J. A. Maintz, and M. A. Viergever, “Mutual-information-based registration of medical images: A survey,” IEEE Trans. Med. Imag., vol. 22, no. 8, pp. 986–1004, Aug. 2003. 





[333] C. Studholme, D. L. G. Hill, and D. J. Hawkes, “An overlap invariant entropy measure of 3D medical image alignment,” Pattern Recognit., vol. 32, no. 1, pp. 71–86, 1999. 





[334] N. D. Cahill, J. A. Schnabel, J. A. Noble, and D. J. Hawkes, “Revisiting overlap invariance in medical image alignment,” in Proc. Comput. Vis. Pattern Recognit. Workshop, 2008, pp. 1–8. 





[335] A. Roche, G. Malandain, X. Pennec, and N. Ayache, “The correlation ratio as a new similarity measure for multimodal image registration,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 1998, pp. 1115–1124. 





[336] J. P. W. Pluim, J. B. A. Maintz, and M. A. Viergever, “F-information measures in medical image registration,” IEEE Trans. Med. Imag., vol. 23, no. 12, pp. 1508–1516, Dec. 2004. 





[337] A. C. Chung, W. M. Wells III, A. Norbash, and W. E. L. Grimson, “Multi-modal image registration by minimizing Kullback-Leibler distance,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2002, pp. 525–532. 





[338] C. Guetter, C. Xu, F. Sauer, and J. Hornegger, “Learning based non-rigid multi-modal image registration using Kullback-Leibler divergence,” in Proc. Int. Conf. Medical Image Comput. Comput.-Assist. Intervent., 2005, pp. 255–262. 





[339] R. Liao, C. Guetter, C. Xu, Y. Sun, A. Khamene, and F. Sauer, “Learning-based 2D/3D rigid registration using Jensen-Shannon divergence for image-guided surgery,” in Proc. Workshop Med. Imag. Augment. Reality, 2006, pp. 228–235. 





[340] A. Rényi, “On measures ofentropy and information,” in Proc. Berkeley Symp. Math. Stat. Probabil., 1961, pp. 547–561. 





[341] Y. He, A. B. Hamza, and H. Krim, “A generalized divergence measure for robust image registration,” IEEE Trans. Signal Process., vol. 51, no. 5, pp. 1211–1220, May 2003. 





[342] H. Neemuchwala, A. O. Hero III, and P. Carson, “Image registration using entropic graph-matching criteria,” in Proc. Asilomar Conf. Signals, Syst. Comput., 2002, pp. 134–138. 





[343] M. R. Sabuncu and P. Ramadge, “Using spanning graphs for efficient image registration,” IEEE Trans. Image Process., vol. 17, no. 5, pp. 788–797, May 2008. 





[344] S. Martin and T. S. Durrani, “A new divergence measure for medical image registration,” IEEE Trans. Image Process., vol. 16, no. 4, pp. 957–966, Apr. 2007. 





[345] D. Rueckert, M. J. Clarkson, D. L. G. Hill, and D. J. Hawkes, “Non-rigid registration using higher-order mutual information,” in Proc. SPIE Med. Imag.: Image Process., 2000, pp. 438–447. 





[346] B. Karaçali, “Information theoretic deformable registration using local image information,” Int. J. Comput. Vis., vol. 72, no. 3, pp. 219–237, 2007. 





[347] C. Studholme, C. Drapaca, B. Iordanova, and V. Cardenas, “Deformation-based mapping of volume change from serial brain MRI in the presence of local tissue contrast change,” IEEE Trans. Med. Imag., vol. 25, no. 5, pp. 626–639, May 2006. 





[348] H. Sundar, D. Shen, G. Biros, C. Xu, and C. Davatzikos, “Robust computation of mutual information using spatially adaptive meshes,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2007, pp. 950–958. 





[349] D. Loeckx, P. Slagmolen, F. Maes, D. Vandermeulen, and P. Suetens, “Nonrigid image registration using conditional mutual information,” IEEE Trans. Med. Imag., vol. 29, no. 1, pp. 19–29, Jan. 2010. 





[350] X. Zhuang, S. Arridge, D. J. Hawkes, and S. Ourselin, “A nonrigid registration framework using spatially encoded mutual information and free-form deformations,” IEEE Trans. Med. Imag., vol. 30, no. 10, pp. 1819–1828, Oct. 2011. 





[351] J. P. W. Pluim, J. B. A. Maintz, and M. A. Viergever, “Image registration by maximization of combined mutual information and gradient information,” IEEE Trans. Med. Imag., vol. 19, no. 8, pp. 809–814, Aug. 2000. 





[352] D. Russakoff, C. Tomasi, T. Rohlfing, and C. R. Maurer, Jr., “Image similarity using mutual information of regions,” in Proc. Eur. Conf. Comput. Vis., 2004, pp. 596–607. 





[353] A. Bardera, M. Feixas, I. Boada, and M. Sbert, “High-dimensional normalized mutual information for image registration using random lines,” in Proc. Int. Workshop Biomed. Image Registrat., 2006, pp. 264–271. 





[354] Z. Yi and S. Soatto, “Multimodal registration via spatial-context mutual information,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2011, pp. 424–435. 





[355] M. Holden, L. D. Griffin, N. Saeed, and D. L. G. Hill, “Multi-channel mutual information using scale space,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2004, pp. 797–804. 





[356] R. Gan, A. C. S. Chung, and S. Liao, “Maximum distance-gradient for robust image registration,” Med. Image Anal., vol. 12, no. 4, pp. 452–468, 2008. 





[357] M. R. Sabuncu and P. J. Ramadge, “Spatial information in entropybased image registration,” in Proc. Int. Workshop Biomed. Image Registrat., 2003, pp. 132–141. 





[358] H. Neemuchwala, III, A. O. Hero, and P. Carson, “Image matching using alpha-entropy measures and entropic graphs,” Signal Process., vol. 85, no. 2, pp. 277–296, 2005. 





[359] M. Staring, U. A. van der Heide, S. Klein, M. A. Viergever, and J. P. W. Pluim, “Registration of cervical MRI using multifeature mutual information,” IEEE Trans. Med. Imag., vol. 28, no. 9, pp. 1412–1421, Sep. 2009. 





[360] C. Studholme, D. L. G. Hill, and D. J. Hawkes, “Incorporating connected region labelling into automated image registration using mutual information,” in Proc. Workshop Math. Methods Biomed. Image Anal., 1996, pp. 23–31. 





[361] Z. F. Knops, J. B. A. Maintz, M. A. Viergever, and J. P. W. Pluim, “Registration using segment intensity remapping and mutual information,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2004, pp. 805–812. 





[362] E. D’Agostino, F. Maes, D. Vandermeulen, and P. Suetens, “An information theoretic approach for non-rigid image registration using voxel class probabilities,” Med. Image Anal., vol. 10, no. 3, pp. 413–431, 2006. 





[363] A. Roche, X. Pennec, G. Malandain, and N. Ayache, “Rigid registration of 3-D ultrasound with MR images: A new approach combining intensity and gradient information,” IEEE Trans. Med. Imag., vol. 20, no. 10, pp. 1038–1049, Oct. 2001. 





[364] W. Wein, S. Brunke, A. Khamene, M. R. Callstrom, and N. Navab, “Automatic CT-ultrasound registration for diagnostic imaging and image-guided intervention,” Med. Image Anal., vol. 12, no. 5, pp. 577–585, 2008. 





[365] F. Michel and N. Paragios, “Image transport regression using mixture of experts and discrete Markov random fields,” in Proc. Int. Symp. Biomed. Imag., 2010, pp. 1229–1232. 





[366] J. B. A. Maintz, P. A. van den Elsen, and M. A. Viergever, “3D multimodality medical image registration using morphological tools,” Image Vis. Comput., vol. 19, no. 1–2, pp. 53–62, 2001. 





[367] E. Haber and J. Modersitzki, “Intensity gradient based registration and fusion of multi-modal images,” Methods Inf. Med., vol. 46, no. 3, pp. 292–299, 2007. 





[368] T. Butz and J.-P. Thiran, “Affine registration with feature space mutual information,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2001, pp. 549–556. 





[369] G. P. Penney, J. M. Blackall, M. S. Hamady, T. Sabharwal, A. Adam, and D. J. Hawkes, “Registration of freehand 3D ultrasound and magnetic resonance liver images,” Med. Image Anal., vol. 8, no. 1, pp. 81–91, 2004. 





[370] A. K. Jain and F. Farrokhnia, “Unsupervised texture segmentation using Gabor filters,” Pattern Recognit., vol. 24, no. 12, pp. 1167–1186, 1991. 





[371] B. Jian, B. C. Vemuri, and J. L. Marroquin, “Robust nonrigid multimodal image registration using local frequency maps,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2005, pp. 504–515. 





[372] A. Andronache, M. von Siebenthal, G. Székely, and P. Cattin, “Nonrigid registration of multi-modal images using both mutual information and cross-correlation,” Med. Image Anal., vol. 12, no. 1, pp. 3–15, 2008. 





[373] M. P. Heinrich, M. Jenkinson, M. Bhushan, T. Matin, F. V. Gleeson, S. M. Brady, and J. A. Schnabel, “MIND: Modality independent neighbourhood descriptor for multi-modal deformable registration,” Med. Image Anal., vol. 16, no. 7, pp. 1423–1435, 2012. 





[374] C. Wachinger and N. Navab, “Entropy and laplacian images: Structural representations for multi-modal registration,” Med. Image Anal., vol. 16, no. 1, pp. 1–17, 2012. 





[375] D. Lee, M. Hofmann, F. Steinke, Y. Altun, N. D. Cahill, and B. Scholkopf, “Learning similarity measure for multi-modal 3D image registration,” in Proc. Int. Conf. Comput. Vis. Pattern Recognit., 2009, pp. 186–193. 





[376] M. M. Bronstein, A. M. Bronstein, F. Michel, and N. Paragios, “Data fusion through cross-modality metric learning using similarity-sensitive hashing,” in Proc. Int. Conf. Comput. Vis. Pattern Recognit., 2010, pp. 3594–3601. 





[377] F. Michel, M. M. Bronstein, A. M. Bronstein, and N. Paragios, “Boosted metric learning for 3d multi-modal deformable registration,” in Proc. Int. Symp. Biomed. Imag., 2011, pp. 1209–1214. 





[378] M. Leventon and W. Grimson, “Multi-modal volume registration using joint intensity distributions,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 1998, pp. 1057–1066. 





Authorized licensed use limited to: FUDAN UNIVERSITY. Downloaded on October 04,2026 at 09:42:24 UTC from IEEE Xplore. Restrictions apply. 





[379] H. J. Johnson and G. E. Christensen, “Consistent landmark and intensity-based image registration,” IEEE Trans. Med. Imag., vol. 21, no. 5, pp. 450–461, May 2002. 





[380] D. Paquin, D. Levy, and L. Xing, “Hybrid multiscale landmark and deformable image registration,” Math. Biosci. Eng., vol. 4, no. 4, pp. 711–737, 2007. 





[381] Y. Yin, E. A. Hoffman, K. Ding, J. M. Reinhardt, and C.-L. Lin, “A cubic b-spline-based hybrid registration of lung CT images for a dynamic airway geometric model with large deformation,” Phys. Med. Biol., vol. 56, no. 1, pp. 203–218, 2011. 





[382] G. Postelnicu, L. Zollei, and B. Fischl, “Combined volumetric and surface registration,” IEEE Trans. Med. Imag., vol. 28, no. 4, pp. 508–522, Apr. 2009. 





[383] E. Gibson, A. R. Khan, and M. F. Beg, “A combined surface and volumetric registration (SAVOR) framework to study cortical biomarkers and volumetric imaging data,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2009, pp. 713–720. 





[384] O. Camara, G. Delso, O. Colliot, A. Moreno-Ingelmo, and I. Bloch, “Explicit incorporation of prior anatomical information into a nonrigid registration of thoracic and abdominal CT and 18-FDG whole-body emission PET images,” IEEE Trans. Med. Imag., vol. 26, no. 2, pp. 164–178, Feb. 2007. 





[385] T. Hartkens, D. L. G. Hill, A. Castellano-Smith, D. J. Hawkes, C. R. Maurer, A. Martin, W. Hall, H. Liu, and C. Truwit, “Using points and surfaces to improve voxel-based non-rigid registration,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2002, pp 565–572. 





[386] X. Papademetris, A. P. Jackowski, R. T. Schultz, L. H. Staib, and J. S. Duncan, “Integrated intensity and point-feature nonrigid registration,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2004, pp. 763–770. 





[387] K. Rohr, P. Cathier, and S. Wörz, “Elastic registration of electrophoresis images using intensity information and point landmarks,” Pattern Recognit., vol. 37, no. 5, pp. 1035–1048, 2004. 





[388] A. Azar, C. Xu, X. Pennec, and N. Ayache, “An interactive hybrid non-rigid registration framework for 3d medical images,” in Proc. Int. Symp. Biomed. Imag., 2006, pp. 824–827. 





[389] S. Wörz and K. Rohr, “Hybrid spline-based elastic image registration using analytic solutions of the Navier equation,” in Bildverarbeitung für die Medizin, 2007, pp. 151–155. 





[390] A. Biesdorf, S. Wörz, H.-J. Kaiser, C. Stippich, and K. Rohr, “Hybrid spline-based multimodal registration using local measures for joint entropy and mutual information,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2009, pp. 607–615. 





[391] H. Lu, P. C. Cattin, and M. Reyes, “A hybrid multimodal non-rigid registration of MR images based on diffeomorphic demons,” in Proc Int. Conf. IEEE Eng. Med. Biol. Soc., 2010, pp. 5951–5954. 





[392] H. Lu, M. Reyes, A. Šerifović, S. Weber, Y. Sakurai, H. Yamagata, and P. C. Cattin, “Multi-modal diffeomorphic demons registration based on point-wise mutual information,” in Proc. Int. Symp. Biomed. Imag., 2010, pp. 372–375. 





[393] A. A. Joshi, D. W. Shattuck, P. M. Thompson, and R. M. Leahy, “Surface-constrained volumetric brain registration using harmonic mappings,” IEEE Trans. Med. Imag., vol. 26, no. 12, pp. 1657–1669, Dec. 2007. 





[394] A. Joshi, R. Leahy, A. W. Toga, and D. Shattuck, “A framework for brain registration via simultaneous surface and volume flow,” in Proc. Int. Conf. Inf. Process. Med. Imag., 2009, pp. 576–588. 





[395] N. Honnorat, R. Vaillant, and N. Paragios, “Graph-based geometriciconic guide-wire tracking,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2011, pp. 9–16. 





[396] U. Kurkure, Y. H. Le, N. Paragios, J. P. Carson, T. Ju, and I. A. Kakadiaris, “Landmark/image-based deformable registration of gene expression data,” in Proc. Int. Conf. Comput. Vis. Pattern Recognit., 2011, pp. 1089–1096. 





[397] V. Siless, P. Guevara, X. Pennec, and P. Fillard, “Joint t1 and brain fiber diffeomorphic registration using the demons,” in Proc. Workshop Multimodal Brain Image Anal., Med. Image Comput. Comput.-Assist. Intervent., 2011, pp. 10–18. 





[398] S. Durrleman, P. Fillard, X. Pennec, A. Trouvé, and N. Ayache, “Registration, atlas estimation and variability analysis of white matter fiber bundles modeled as currents,” NeuroImage, vol. 55, no. 3, pp. 1073–1090, 2011. 





[399] A. Cifor, L. Risser, D. Chung, E. M. Anderson, and J. A. Schnabel, “Hybrid feature-based log-demons registration for tumour tracking in 2-d liver ultrasound images,” in Proc. Int. Symp. Biomed. Imag., 2012, pp. 724–727. 





[400] S. Klein, M. Staring, and J. P. W. Pluim, “Evaluation of optimization methods for nonrigid medical image registration using mutual information and B-splines,” IEEE Trans. Image Process., vol. 16, no. 12, pp. 2879–2890, Dec. 2007. 





[401] J. J. Moré and D. J. Thuente, “Line search algorithms with guaranteed sufficient decrease,” ACM Trans. Math. Software, vol. 20, no. 3, pp. 286–307, 1994. 





[402] L. Grippo, F. Lampariello, and S. Lucidi, “A nonmonotone line search technique for Newton’s method,” SIAM J. Numerical Anal., vol. 23, no. 4, pp. 707–716, 1986. 





[403] W. H. Press, S. A. Teukolsky, W. T. Vetterling, and B. P. Flannery, Numerical Recipes in C: The Art of Scientific Computing. Cambridge, U.K.: Cambridge Univ. Press. 





[404] R. Fletcher and C. M. Reeves, “Function minimization by conjugate gradients,” Comput. J., vol. 7, no. 2, pp. 149–154, 1964. 





[405] E. Pollak and G. Ribière, “Note sur la convergence de méthodes de directions conjuguées,” Revue Française d’Informatique et de Recherche Opérationnelle, vol. 3, no. 16, pp. 35–43, 1969. 





[406] B. T. Polyak, “The conjugate gradient method in extremal problems,” USSR Computat. Math. Math. Phys., vol. 9, no. 4, pp. 94–112, 1969. 





[407] M. R. Hestenes and E. Stiefel, “Methods of conjugate gradients for solving linear systems,” J. Res. Nat. Bureau Standards, vol. 49, no. 6, pp. 409–436, 1952. 





[408] W. W. Hager and H. Zhang, “A survey ofnonlinear conjugate gradient methods,” Pacific J. Optimizat., vol. 2, no. 1, pp. 35–58, 2006. 





[409] N. J. Tustison, B. B. Avants, and J. C. Gee, “Directly manipulated freeform deformation image registration,” IEEE Trans. Image Process., vol. 18, no. 3, pp. 624–635, Mar. 2009. 





[410] M. J. D. Powell, “How bad are the BFGs and DFP methods when the objective function is quadratic?,” Math. Programm., vol. 34, no. 1, pp. 34–47, 1986. 





[411] R. H. Byrd, J. Nocedal, and Y.-X. Yuan, “Global convergence ofa class of quasi-newton methods on convex problems,” SIAM J. Num. Anal., vol. 24, no. 5, pp. 1171–1190, 1987. 





[412] D. Zikic, M. Baust, A. Kamen, and N. Navab, “A general preconditioning scheme for difference measures in deformable registration,” in Proc. Int. Conf. Comput. Vis., 2011, pp. 49–56. 





[413] P. Thévenaz and M. Unser, “Optimization of mutual information for multiresolution image registration,” IEEE Trans. Image Process., vol. 9, no. 12, pp. 2083–2099, Dec. 2000. 





[414] S. Klein, J. P. W. Pluim, M. Staring, and M. A. Viergever, “Adaptive stochastic gradient descent optimisation for image registration,” Int. J. Comput. Vis., vol. 81, no. 3, pp. 227–239, 2009. 





[415] R. Bhagalia, J. A. Fessler, and B. Kim, “Accelerated nonrigid intensity-based image registration using importance sampling,” IEEE Trans. Med. Imag., vol. 28, no. 8, pp. 1208–1216, Aug. 2009. 





[416] L. R. Ford and D. R. Fulkerson, . Princeton, NJ: Princeton Univ. Press. 





[417] D. M. Greig, B. T. Porteous, and A. H. Seheult, “Exact maximum a posteriori estimation for binary images,” J. R. Stat. Soc. Ser. B (Methodol.), vol. 51, no. 2, pp. 271–279, 1989. 





[418] Y. Boykov, O. Veksler, and R. Zabih, “Fast approximate energy minimization via graph cuts,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 23, no. 11, pp. 1222–1239, Nov. 2001. 





[419] T. W. H. Tang and A. C. S. Chung, “Non-rigid image registration using graph-cuts,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2007, pp. 916–924. 





[420] R. W. K. So and A. C. S. Chung, “Multi-level non-rigid image registration using graph-cuts,” in Proc. Int. Conf. Acoust., Speech Signal Process., 2009, pp. 397–400. 





[421] R. W. K. So and A. C. S. Chung, “Non-rigid image registration by using graph-cuts with mutual information,” in Proc. Int. Conf. Image Process., 2010, pp. 4429–4432. 





[422] R. W. K. So, T. W. H. Tang, and A. C. S. Chung, “Non-rigid image registration of brain magnetic resonance images using graph-cuts,” Pattern Recognit., vol. 44, no. 10, pp. 2450–2467, 2011. 





[423] J. Pearl, Probabilistic Reasoning in Intelligent Systems: Networks of Plausible Inference. Burlington, MA: Morgan Kaufmann, 1988. 





[424] B. J. Frey and D. J. C. MacKay, “A revolution: Belief propagation in graphs with cycles,” in Proc. Conf. Adv. Neural Inf. Process. Syst., 1997, pp. 479–485. 





[425] K. P. Murphy, Y. Weiss, and M. I. Jordan, “Loopy belief propagation for approximate inference: An empirical study,” in Proc. Conf. Uncert. Artif. Intell., 1999, pp. 467–475. 





[426] Q. Yang, L. Wang, and N. Ahuja, “A constant-space belief propagation algorithm for stereo matching,” in Proc. Int. Conf. Comput. Vis. Pattern Recognit., 2010, pp. 1458–1465. 





[427] M. P. Heinrich, M. Jenkinson, S. J. M. Brady, and J. A. Schnabel, “Non-rigid image registration through efficient discrete optimization,” in Proc. Conf. Med. Image Anal. Understand., 2011, pp. 1–5. 





[428] A. Shekhovtsov, I. Kovtun, and V. Hlaváč, “Efficient MRF deformation model for non-rigid image matching,” Comput. Vis. Image Understand., vol. 112, no. 1, pp. 91–99, 2008. 





[429] K. J. Lee, D. Kwon, I. D. Yun, and S. U. Lee, “Deformable 3d volume registration using efficient MRFs model with decomposed nodes,” in Proc. Br. Mach. Vis. Conf., 2008, pp. 59.1–59.10. 





[430] C. Liu, J. Yuen, and A. Torralba, “SIFT flow: Dense correspondence across scenes and its applications,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 33, no. 5, pp. 978–994, May 2011. 





[431] D. Kwon, K. J. Lee, I. D. Yun, and S. U. Lee, “Nonrigid image registration using higher-order MRF model with dense local descriptor,” in Proc. Comput. Vis. Pattern Recognit. Workshop, 2011. 





[432] N. Komodakis and G. Tziritas, “Approximate labeling via graph cuts based on linear programming,” IEEE Trans. Pattern Anal. Mach. Intell., vol. 29, no. 8, pp. 1436–1453, Aug. 2007. 





[433] N. Komodakis, G. Tziritas, and N. Paragios, “Performance vs computational efficiency for optimizing single and dynamic MRFs: Setting the state of the art with primal-dual strategies,” Comput. Vis. Image Understand., vol. 112, no. 1, pp. 14–29, 2008. 





[434] B. Glocker, N. Komodakis, G. Tziritas, N. Navab, and N. Paragios, “Dense image registration through MRFs and efficient linear programming,” Med. Image Anal., vol. 12, no. 6, pp. 731–741, 2008. 





[435] B. Glocker, A. Sotiras, N. Komodakis, and N. Paragios, “Deformable medical image registration: Setting the state of the art with discrete methods,” Annu. Rev. Biomed. Eng., vol. 13, pp. 219–244, 2011. 





[436] B. Glocker, N. Komodakis, N. Paragios, C. Glaser, G. Tziritas, and N. Navab, “Primal/dual linear programming and statistical atlases for cartilage segmentation,” in Proc. Int. Conf. Med. Image Comput. Comput.- Assist. Intervent., 2007, pp. 536–543. 





[437] A. Sotiras, R. Neji, J.-F. Deux, N. Komodakis, G. Fleury, and N. Paragios, “A Kernel-based graphical model for diffusion tensor registration,” in Proc. Int. Symp. Biomed. Imag., 2010, pp. 524–527. 





[438] A. Sotiras, N. Komodakis, B. Glocker, J.-F. Deux, and N. Paragios, “Graphical models and deformable diffeomorphic population registration using global and local metrics,” in Proc. Int. Conf. Med. Image Comput. Comput.-Assist. Intervent., 2009, pp. 672–679. 





[439] A. Sotiras, N. Komodakis, G. Langs, and N. Paragios, “Atlas-based deformable mutual population segmentation,” in Proc. Int. Symp. Biomed. Imag., 2009, pp. 5–8. 





[440] M. Savinaud, A. Sotiras, S. Maitrejean, and N. Paragios, “Bioluminescence enhancement through fusion of optical imaging and cinematic video flow,” in Proc. Int. Symp. Biomed. Imag., 2010, pp. 688–691. 





[441] D. Zikic, B. Glocker, O. Kutter, M. Groher, N. Komodakis, A. Kamen, N. Paragios, and N. Navab, “Linear intensity-based image registration by Markov random fields and discrete optimization,” Med. Image Anal., vol. 14, no. 4, pp. 550–562, 2010. 





[442] D. Kwon, K. Lee, I. Yun, and S. Lee, “Nonrigid image registration using dynamic higher-order MRF model,” in Proc. Eur. Conf. Comput. Vis., 2008, pp. 373–386. 





[443] K. J. Lee, D. Kwon, I. D. Yun, and S. U. Lee, “Optical flow estimation with adaptive convolution kernel prior on discrete framework,” in Proc. Int. Conf. Comput. Vis. Pattern Recognit., 2010, pp. 2504–2511. 





[444] J. Santamaría, O. Cordón, and S. Damas, “A comparative study of state-of-the-art evolutionary image registration methods for 3D modeling,” Comput. Vis. Image Understand., vol. 115, no. 9, pp. 1340–1354, 2011. 





[445] N. Hansen and A. Ostermeier, “Completely derandomized self-adaptation in evolution strategies,” Evolution. Computat., vol. 9, no. 2, pp. 159–195, 2001. 





[446] W. R. Crum, L. D. Griffin, D. L. G. Hill, and D. J. Hawkes, “Zen and the art of medical image registration: Correspondence, homology, and quality,” NeuroImage, vol. 20, no. 3, pp. 1425–1437, 2003. 





[447] D. W. Shattuck, M. Mirza, V. Adisetiyo, C. Hojatkashani, G. Salamon, K. L. Narr, R. A. Poldrack, R. M. Bilder, and A. W. Toga, “Construction of a 3d probabilistic atlas of human cortical structures,” NeuroImage, vol. 39, no. 3, pp. 1064–1080, 2008. 





[448] Massachusetts General Hospital Center for Morphometric Analysis, Internet brain segmentation repository [Online]. Available: http://www.cma.mgh.harvard.edu/ibsr/ 





[449] A. Klein, J. Andersson, B. A. Ardekani, J. Ashburner, B. Avants, M.-C. Chiang, G. E. Christensen, D. L. Collins, J. Gee, P. Hellier, J. H. Song, M. Jenkinson, C. Lepage, D. Rueckert, P. Thompson, T. Vercauteren, R. P. Woods, J. J. Mann, and R. V. Parsey, “Evaluation of 14 nonlinear deformation algorithms applied to human brain mri registration,” NeuroImage, vol. 46, no. 3, pp. 786–802, 2009. 





[450] G. Christensen, X. Geng, J. Kuhl, J. Bruss, T. Grabowski, I. Pirwani, M. Vannier, J. Allen, and H. Damasio, “Introduction to the non-rigid image registration evaluation project (NIREP),” in Proc. Int. Workshop Biomed. Image Registrat., 2006, pp. 128–135. 





[451] T. Rohlfing, “Image similarity and tissue overlaps as surrogates for image registration accuracy: Widely used but unreliable,” IEEE Trans. Med. Imag., vol. 31, no. 2, pp. 153–163, Feb. 2012. 





[452] J. Vandemeulebroucke, D. Sarrut, and P. Clarysse, “The popi-model, a point-validated pixel-based breathing thorax model,” in Int. Conf. Use Comput. Radiat. Therapy, 2007, pp. 195–199 [Online]. Available: http://www.creatis.insa-lyon.fr/rio/popi-model 





[453] R. Castillo, E. Castillo, R. Guerra, V. E. Johnson, T. McPhail, A. K. Garg, and T. Guerrero, “A framework for evaluation of deformable image registration spatial accuracy using large landmark point sets,” Phys. Med. Biol., vol. 54, no. 7, pp. 1849–1870, 2009. 





[454] K. Murphy, B. van Ginneken, S. Klein, M. Staring, B. J. de Hoop, M. A. Viergever, and J. P. W. Pluim, “Semi-automatic construction of reference standards for evaluation ofimage registration,” Med. Image Anal., vol. 15, no. 1, pp. 71–84, 2011. 





[455] K. Murphy, B. van Ginneken, J. Reinhardt, S. Kabus, K. Ding, X. Deng, K. Cao, K. Du, G. Christensen, V. Garcia, T. Vercauteren, N. Ayache, O. Commowick, G. Malandain, B. Glocker, N. Paragios, N. Navab, V. Gorbunova, J. Sporring, M. de Bruijne, X. Han, M. Heinrich, J. Schnabel, M. Jenkinson, C. Lorenz, M. Modat, J. McClelland, S. Ourselin, S. Muenzing, M. Viergever, D. De Nigris, D. Collins, T. Arbel, M. Peroni, R. Li, G. Sharp, A. Schmidt-Richberg, J. Ehrhardt, R. Werner, D. Smeets, D. Loeckx, G. Song, N. Tustison, B. Avants, J. Gee, M. Staring, S. Klein, B. Stoel, M. Urschler, M. Werlberger, J. Vandemeulebroucke, S. Rit, D. Sarrut, and J. Pluim, “Evaluation of registration methods on thoracic CT: The empire10 challenge,” IEEE Trans. Med. Imag., vol. 30, no. 11, pp. 1901–1920, Nov. 2011. 

