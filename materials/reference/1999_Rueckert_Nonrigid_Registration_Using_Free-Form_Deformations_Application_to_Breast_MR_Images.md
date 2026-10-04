# Nonrigid Registration Using Free-Form Deformations: Application to Breast MR Images

D. Rueckert,* L. I. Sonoda, C. Hayes, D. L. G. Hill, M. O. Leach, and D. J. Hawkes 

Abstract— In this paper we present a new approach for the nonrigid registration of contrast-enhanced breast MRI. A hierarchical transformation model of the motion of the breast has been developed. The global motion of the breast is modeled by an affine transformation while the local breast motion is described by a free-form deformation (FFD) based on B-splines. Normalized mutual information is used as a voxel-based similarity measure which is insensitive to intensity changes as a result of the contrast enhancement. Registration is achieved by minimizing a cost function, which represents a combination of the cost associated with the smoothness of the transformation and the cost associated with the image similarity. The algorithm has been applied to the fully automated registration of three-dimensional (3-D) breast MRI in volunteers and patients. In particular, we have compared the results of the proposed nonrigid registration algorithm to those obtained using rigid and affine registration techniques. The results clearly indicate that the nonrigid registration algorithm is much better able to recover the motion and deformation of the breast than rigid or affine registration algorithms. 

## I. INTRODUCTION

of women will develop the disease in the United Kingdom [1]. The major goals of breast cancer diagnosis are early detection of malignancy and its differentiation from other breast disease. Currently, the detection and diagnosis of breast cancer primarily relies on X-ray mammography. For further differentiation of mammographic or clinical abnormalities, ultrasonography, transcutaneous biopsy, and MRI are used. Although X-ray mammography has the advantage of high sensitivity, almost approaching 100%, in fatty breast tissue, high resolution up to 50 m, and low cost, it has a number of disadvantages, such as low sensitivity in dense glandular breast tissue, low specificity, and poor signal-to-noise ratio. Furthermore, the projective nature of the images and the exposure to radiation limit its applicability, especially for young premenopausal women with a genetic predisposition to develop breast cancer. 

This has led to the investigation of alternative imaging modalities, such as MRI, for the detection and diagnosis of breast cancer [2]. Even though MRI mammography has disadvantages, such as a low spatial resolution of around 1 mm and the need for contrast agents, it has a number of advantages, including the tomographic, and therefore threedimensional (3-D) nature, of the images. This allows the application of MRI mammography to breasts with dense tissue, postoperative scarring, and silicon implants. Furthermore, the lack of radiation makes it applicable to young premenopausal women. Typically, the detection of breast cancer in MRI requires the injection of a contrast agent such as Gadolinium DTPA. It is known that the contrast agent uptake curves of malignant disease differ from benign disease and this property can be used to identify cancerous lesions [3]. To quantify the rate of uptake, a 3-D MRI scan is acquired prior to the injection of contrast media, followed by a dynamic sequence of 3-D MRI scans. The rate of uptake can be estimated from the difference between pre- and postcontrast images. Any motion of the patient between scans, or even normal respiratory and cardiac motion, complicates the estimation of the rate of uptake of contrast agent by the breast tissue. 

To facilitate the analysis of pre- and postcontrast enhanced MRI, Zuo et al. [4] proposed a registration algorithm which minimizes the ratio of variance between images. However, their algorithm is based on the assumption that the breast is only undergoing rigid motion. Kumar et al. [5] proposed a nonrigid registration technique which uses an optical-flow type algorithm, but is based on the assumption that the intensities in the pre- and postcontrast enhanced images remain constant. A similar approach has been suggested by Fischer et al. [6]. To overcome the problems caused by nonuniform intensity change, Hayton et al. [7] developed a pharmacokinetic model, which is combined with an optical-flow registration algorithm. This algorithm has been applied to the registration of twodimensional (2-D) breast MRI, but relies on the assumption that the change of intensities can be sufficiently explained by the pharmacokinetic model, which is not always the case. 

Any registration algorithm for the motion correction of contrast-enhanced breast MRI must take into account that the breast tissue deforms in a nonrigid fashion and that the image intensity and contrast will change, due to the uptake of the contrast agent. In recent years, many voxelbased similarity measures have shown promising results for multimodality image registration (for a detailed overview see [8]). In particular, voxel-based similarity measures based on joint entropy [9], mutual information [10]–[13], and normalized mutual information [14], [15] have been shown to align images acquired with different imaging modalities, robustly. However, most of these approaches are limited either to rigid or affine transformations. In contrast, many nonrigid registration algorithms based on elastic deformations, such as animal [16] or demons [17], rely on the assumption that the intensity of tissues between images remains constant. This is also true for nonrigid registration algorithms based on fluid deformations [18], [19]. A notable exception is the registration algorithm proposed by Meyer et. al [20], which is based on a thin-plate spline deformation and uses mutual information as a voxel-based similarity measure. However, due to prohibitive computational complexity of the thin-plate spline warps, the registration is restricted to a very limited number of degrees of freedom. This is not sufficient for most applications, which involve significant nonrigid deformations. 

In this paper, we develop an algorithm for the nonrigid registration of 3-D contrast-enhanced breast MRI, which combines the advantages of voxel-based similarity measures, such as mutual information, with a nonrigid transformation model of the breast. The next section introduces a hierarchical transformation model which captures the global and local motion of the breast. The global motion of the breast is modeled by an affine transformation, while the local breast motion is described by a free-form deformation (FFD) based on B-splines. Since the intensity and contrast between the preand postcontrast enhanced images will change, we will use voxel-based similarity measures based on normalized mutual information. Section III shows results of the application of the algorithm to volunteer as well as clinical patient data. In addition, the results obtained by the nonrigid registration algorithm are compared with those of rigid and affine registration algorithms. These results demonstrate that rigid and affine transformation models often are not sufficient to model the motion of the breast adequately. Finally, Section IV summarizes the results and discusses current and future work in this area. 

## II. IMAGE REGISTRATION

The goal of image registration in contrast-enhanced breast MRI is to relate any point in the postcontrast enhanced sequence to the precontrast enhanced reference image, i.e., to find the optimal transformation $( x , y , z ) \mapsto ( x ^ { \prime } , y ^ { \prime } , z ^ { \prime } )$ which maps any point in the dynamic image sequence $I ( x , y , z , t )$ at time into its corresponding point in the reference image $I ( x ^ { \prime } , y ^ { \prime } , z ^ { \prime } , t _ { 0 } )$ , taken at time $t _ { 0 } .$ . In general, the motion of the breast is nonrigid so that rigid or affine transformations alone are not sufficient for the motion correction of breast MRI. Therefore, we develop a combined transformation which consists of a global transformation and a local transformation 

$$
\mathbf {T} (x, y, z) = \mathbf {T} _ {\text { global }} (x, y, z) + \mathbf {T} _ {\text { local }} (x, y, z).\tag{1}
$$

## A. Global Motion Model

The global motion model describes the overall motion of the breast. The simplest choice is a rigid transformation which is parameterized by 6 degrees of freedom, describing the rotations and translations of the breast. A more general class of transformations are affine transformations, which have six additional degrees of freedom, describing scaling and shearing. In 3-D, an affine transformation can be written as 

$$
\mathbf {T} _ {\text {global}} (x, y, z) = \left( \begin{array}{c c c} \theta_ {1 1} & \theta_ {1 2} & \theta_ {1 3} \\ \theta_ {2 1} & \theta_ {2 2} & \theta_ {2 3} \\ \theta_ {3 1} & \theta_ {3 2} & \theta_ {3 3} \end{array} \right) \left( \begin{array}{c} x \\ y \\ z \end{array} \right) + \left( \begin{array}{c} \theta_ {1 4} \\ \theta_ {2 4} \\ \theta_ {3 4} \end{array} \right)\tag{2}
$$

where the coefficients parameterize the 12 degrees of freedom of the transformation. In a similar fashion, the global motion model can be extended to higher order global transformations, such as trilinear or quadratic transformations [21]. 

## B. Local Motion Model

The affine transformation captures only the global motion of the breast. An additional transformation is required, which models the local deformation of the breast. The nature of the local deformation of the breast can vary significantly across patients and with age. Therefore, it is difficult to describe the local deformation via parameterized transformations. Instead, we have chosen an FFD model, based on B-splines [22], [23], which is a powerful tool for modeling 3-D deformable objects and has been previously applied to the tracking and motion analysis in cardiac images [24]. The basic idea of FFD’s is to deform an object by manipulating an underlying mesh of control points. The resulting deformation controls the shape of the 3-D object and produces a smooth and $C ^ { 2 }$ continuous transformation. 

To define a spline-based FFD, we denote the domain of the image volume as $\Omega = \{ ( x , y , z ) | 0 \leq x < X , 0 \leq y < Y$ $0 \leq z < Z \}$ . Let denote a $n _ { x } \times n _ { y } \times n _ { z }$ mesh of control points $\phi _ { i , j , k }$ with uniform spacing . Then, the FFD can be written as the 3-D tensor product of the familiar 1-D cubic B-splines 

$$
\begin{array}{l}\mathbf{T}_{\mathrm{local}}(x,y,z)\\ = \sum_{l = 0}^{3}\sum_{m = 0}^{3}\sum_{n = 0}^{3}B_{l}(u)B_{m}(v)B_{n}(w)\phi_{i + l,j + m,k + n} \end{array}\tag{3}
$$

where $i = \lfloor x / n _ { x } \rfloor - 1 , j = \lfloor y / n _ { y } \rfloor - 1 , k = \lfloor z / n _ { z } \rfloor - 1$ $u = x / n _ { x } - \left\lfloor x / n _ { x } \right\rfloor , v = y / n _ { y } - \left\lfloor y / n _ { y } \right\rfloor , w = z / n _ { z } - \left\lfloor z / n _ { z } \right\rfloor$ and where $B _ { l }$ represents the th basis function of the B-spline [22], [23] 

$$
\begin{array}{r l} & B _ {0} (u) = (1 - u) ^ {3} / 6 \\ & B _ {1} (u) = (3 u ^ {3} - 6 u ^ {2} + 4) / 6 \\ & B _ {2} (u) = (- 3 u ^ {3} + 3 u ^ {2} + 3 u + 1) / 6 \\ & B _ {3} (u) = u ^ {3} / 6. \end{array}
$$

In contrast to thin-plate splines [25] or elastic-body splines [26], B-splines are locally controlled, which makes them computationally efficient even for a large number of control points. In particular, the basis functions of cubic B-splines have a limited support, i.e., changing control point $\phi _ { i , j , k }$ affects the transformation only in the local neighborhood of that control point. 

The control points act as parameters of the B-spline FFD and the degree of nonrigid deformation which can be modeled depends essentially on the resolution of the mesh of control points . A large spacing of control points allows modeling of global nonrigid deformations, while a small spacing of control points allows modeling of highly local nonrigid deformations. At the same time, the resolution of the control point mesh defines the number of degrees of freedom and, consequently, the computational complexity. For example, a B-spline FFD defined by ${ \textrm { a } } 1 0 \ \times \ 1 0 \ \times \ 1 0$ mesh of control points yields a transformation with 3000 degrees of freedom. The tradeoff between model flexibility and computational complexity is mainly an empirical choice which is determined by the accuracy required to model the deformability of the breast tissue versus the increase in computing time. In order to achieve the best compromise between the degree of nonrigid deformation required to model the motion of the breast and the associated computational cost, we have implemented a hierarchical multiresolution approach [23] in which the resolution of the control mesh is increased, along with the image resolution, in a coarse to fine fashion. 

Let $\Phi ^ { 1 } , \cdots , \Phi ^ { L }$ denote a hierarchy of control point meshes at different resolutions. For simplicity, we will assume that the spacing between control points decreases from $\Phi ^ { l }$ to control mesh $\Phi ^ { l + 1 }$ , i.e., the resolution of the control mesh is increasing. Each control mesh $\Phi ^ { l }$ and the associated splinebased FFD defines a local transformation $\mathbf { T } _ { \mathrm { l o c a l } } ^ { l }$ at each level of resolution and their sum defines the local transformation $\mathbf { T } _ { \mathrm { l o c a l } }$ 

$$
\mathbf {T} _ {\mathrm{local}} (x, y, z) = \sum_ {l = 1} ^ {L} \mathbf {T} _ {\mathrm{local}} ^ {l} (x, y, z).\tag{4}
$$

In this case, the local transformation is represented as a combination of B-spline $\mathrm { F P D } ^ { \prime } \mathbf { s }$ at increasing resolutions of the control point mesh. To avoid the overhead of calculating several B-spline $\mathrm { F P D } ^ { \prime } \mathbf { s }$ separately, we represent the local transformation by a single B-spline FFD whose control point mesh is progressively refined. In this case, the control point mesh at level is refined by inserting new control points to create the control point mesh at level $l + 1$ . We will assume that the control point spacing is halved in every step. In this case, the position of control point $\phi _ { 2 i , 2 j , 2 k } ^ { l + 1 }$ coincides with that of control point $\phi _ { i , j , k } ^ { l }$ and the values of the new control points $\Phi ^ { l + 1 }$ can be calculated directly from those of $\Phi ^ { l }$ , using a B-spline subdivision algorithm [27]. 

In general, the local deformation of the breast tissues should be characterized by a smooth transformation. To constrain the spline-based FFD transformation to be smooth, one can introduce a penalty term which regularizes the transformation. The general form of such a penalty term has been described by Wahba [28]. In 3-D, the penalty term takes the following form: 

$$
\mathcal {C} _ {\mathrm{smooth}} = \frac {1}{V} \int_ {0} ^ {X} \int_ {0} ^ {Y} \int_ {0} ^ {Z} \left[ \left(\frac {\partial^ {2} \mathbf {T}}{\partial x ^ {2}}\right) ^ {2} + \left(\frac {\partial^ {2} \mathbf {T}}{\partial y ^ {2}}\right) ^ {2} \right.
$$

$$
\begin{array}{l} + \left(\frac {\partial^ {2} \mathbf {T}}{\partial z ^ {2}}\right) ^ {2} + 2 \left(\frac {\partial^ {2} \mathbf {T}}{\partial x y}\right) ^ {2} + 2 \left(\frac {\partial^ {2} \mathbf {T}}{\partial x z}\right) ^ {2} \\ + \left. 2 \left(\frac {\partial^ {2} \mathbf {T}}{\partial y z}\right) ^ {2} \right] d x d y d z \end{array}\tag{5}
$$

where $V$ denotes the volume of the image domain. This quantity is the 3-D counterpart of the 2-D bending energy of a thin-plate of metal and defines a cost function which is associated with the smoothness of the transformation. Note that the regularization term is zero for any affine transformations and, therefore, penalizes only nonaffine transformations [28]. 

## C. Normalized Mutual Information

To relate a postcontrast enhanced image to the precontrast enhanced reference image, we must define a similarity criterion which measures the degree of alignment between both images. Given that the image intensity might change after the injection of the contrast agent, one cannot use a direct comparison of image intensities, i.e., sum of squared differences or correlation, as a similarity measure. An alternative voxel-based similarity measure is mutual information (MI), which has been independently proposed by Collignon [10] and Viola [11], and which has been shown to align images from different modalities accurately and robustly [29]. Mutual information is based on the concept of information theory and expresses the amount of information that one image contains about a second image 

$$
\mathcal {C} _ {\mathrm{similarity}} (A, B) = H (A) + H (B) - H (A, B)\tag{6}
$$

where $H ( A ) , H ( B )$ denote the marginal entropies of $A ,$ B and $H ( A , B )$ denotes their joint entropy, which is calculated from the joint histogram of and . If both images are aligned, the mutual information is maximized. It has been shown by Studholme [14] that mutual information itself is not independent of the overlap between two images. To avoid any dependency on the amount of image overlap, Studholme suggested the use of normalized mutual information (NMI) as a measure of image alignment 

$$
\mathcal {C} _ {\mathrm{similarity}} (A, B) = \frac {H (A) + H (B)}{H (A , B)}.\tag{7}
$$

Similar forms of normalized mutual information have been proposed by Maes et al. [15]. 

## D. Optimization

To find the optimal transformation, we minimize a cost function associated with the global transformation parameters , as well as the local transformation parameters . The cost function comprises two competing goals. The first term represents the cost associated with the image similarity $\mathcal { C } _ { \mathrm { s i m i l a r i t y } }$ in (7), while the second term corresponds to the cost associated with the smoothness of the transformation $\mathcal { C } _ { \mathrm { s m o o t h } }$ in (5) 

$$
\mathcal {C} (\Theta , \Phi) = - \mathcal {C} _ {\text {similarity}} (I (t _ {0}), \mathbf {T} (I (t))) + \lambda \mathcal {C} _ {\text {smooth}} (\mathbf {T}).\tag{8}
$$

Here, is the weighting parameter which defines the tradeoff between the alignment of the two image volumes and the smoothness of the transformation. For the purpose of this paper, we have determined the value of experimentally and found that a value of $\lambda = 0 . 0 1$ provides a good compromise between the two competing terms of the cost function. We have also observed that the intrinsic smoothness properties of B-splines mean that the choice of is not critical for low resolutions of the control point mesh. The regularization term is more important for high resolutions of the control point mesh. The reason for this is the fact that the ability of the FFD to model localized deformations increases with decreasing control point spacing. This raises the need for regularization, especially for dense control point meshes. 

calculate the optimal affine transformation parameters $\Theta$ by maximising eq. (7)  
initialize the control points $\Phi$ .  
repeat  
calculate the gradient vector of the cost function in eq. (8) with respect to the non-rigid transformation parameters $\Phi$ : $\nabla C = \frac{\partial C(\Theta, \Phi^l)}{\partial \Phi^l}$ while $||\nabla C|| > \epsilon$ do  
recalculate the control points $\Phi = \Phi + \mu \frac{\nabla C}{||\nabla C||}$ recalculate the gradient vector $\nabla C$ increase the control point resolution by calculating new control points $\Phi^{l+1}$ from $\Phi^l$ .  
increase the image resolution.  
until finest level of resolution is reached. 


Fig. 1. The nonrigid registration algorithm.


For computational efficiency, the optimization proceeds in several stages. During the first stage, the affine transformation parameters are optimized, using an iterative multiresolution search strategy [13]. Since the smoothness term of the cost function in (5) is zero for any affine transformation, this step is equivalent to maximizing the image similarity measure defined in (7). During the subsequent stage, the nonrigid transformation parameters are optimized as a function of the cost function in (8). In each stage, we employ a simple iterative gradient descent technique which steps in the direction of the gradient vector with a certain step size $\mu .$ The algorithm stops if a local optimum of the cost function has been found. In practice, it is sufficient to assume a local optimum if $\| \nabla { \mathcal { C } } \| \leq \epsilon$ for some small positive value . The nonrigid registration algorithm can be summarized in Fig. 1. 

## III. RESULTS

We have applied the registration algorithm to volunteer data without contrast enhancement, as well as to clinical patient data with contrast enhancement. To assess the quality of the registration in volunteer data, we have calculated the mean and variance of the squared sum of intensity differences (SSD) 

$$
\mathrm{SSD} = \frac {1}{n} \sqrt {\sum (I (t _ {0}) - \mathbf {T} (I (t))) ^ {2}}\tag{9}
$$

as well as the correlation coefficient (CC) 

$$
\mathrm{CC} = \frac {\sum (I (t _ {0}) - \overline {{I}} (t _ {0})) (\mathbf {T} (I (t)) - \mathbf {T} (\overline {{I}} (t)))}{\sqrt {\sum (I (t _ {0}) - \overline {{I}} (t _ {0})) ^ {2} \sum (\mathbf {T} (I (t)) - \mathbf {T} (\overline {{I}} (t))) ^ {2}}}.\tag{10}
$$

Here $\overline { { I } } ( t _ { 0 } ) , \overline { { I } } ( t )$ denote the average intensities of the images before and after motion and the summation includes all voxels within the overlap of both images. In these images, the SSD and the CC provide an indirect measure of the registration quality as the position of the breast tissue changes, but the tissue composition, and hence image intensity, does not. Since the motion of each breast is normally uncorrelated, we have manually defined a rectangular region of interest (ROI) around each breast and then registered both ROI’s independently. 

## A. Volunteer Data

To test the ability of the algorithm to correct the nonrigid motion of the breast, two separate 3-D MR scans of eight volunteers were acquired (aged between 28–47 yr). After the first scan each volunteer was asked to move inside the scanner. For the volunteer studies, a 3-D FLASH sequence was used with TR ms, $\mathrm { T E } ~ = ~ 5 ~ \mathrm { m s }$ , flip angle $3 5 ^ { \circ } , \mathrm { F O V } = 3 4 0$ mm, and coronal slice orientation. The MR images were acquired on a 1.5 Tesla Siemens Vision MR system without contrast enhancement. The images have a size of $2 5 6 \times 2 5 6 \times 6 4$ voxels and spatial resolution of 1.33 $\times \ 1 . 3 3 \times 2 . 5 \ \mathrm { m m }$ . An example of these images before and after motion is shown in Fig. 2(a) and (b). The corresponding difference image is shown in Fig. 2(c). Ideally, we would expect that the difference image only shows the underlying noise of the image acquisition. However, the effect of the misregistration due to the motion of the breast is clearly visible in the difference image. We have compared three different types of transformations: Pure rigid and affine transformations as well as the proposed nonrigid transformation model. The registration results based on the different transformation models and the corresponding difference images are shown in Fig. 3(a)–(f). After rigid and affine registration there is still a considerable amount of misregistration visible in the difference image. However, after nonrigid registration the amount of misregistration visible in the difference image has been reduced significantly. 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/f40fd8535de9a7615fd35495bee29d370918a960a23d74accf3c4109fa17d2e4.jpg)



(a)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/65628ae1c1133ad66fbad99b9930f07373cf8988d18b361f493314479c0845fc.jpg)



(b)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/7af7c87b3325d850a9d021fb38761c8e2cf11a1d22a2980f4c298c79a557b3c5.jpg)



(c)



Fig. 2. Example of misregistration caused by motion of a volunteer. (a) Before motion. (b) After motion. (c) After subtracting (b) from (a) without registration.


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/de1cfb3d30f43539d822eb1a8f99de10fa27fef4b90de0c721a3c0fa9a121f78.jpg)



(a)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/1f49aef2ff4c04d7955979a65c2eea123ad764a3b99cba10984d5aa61e8f0a10.jpg)



(b)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/ce99ea91a9ef3da6f36ae83b12042ab1166d6b4076589d458573bbda7de6e2f4.jpg)



(c)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/8a5f7fd9af24173dcec206cce8d4b5ffff8589946b0b6b8de1aa25f0985c5ea6.jpg)



(d)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/b15e1a4ca36e1c91a364df9cf7e8bbea8306455097b383a665b28ba7319a742c.jpg)



(e)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/fbf22a044a971e1024608698eac01a4bd87c7e3eaf1e9464ea01f21d465422f8.jpg)



(f)



Fig. 3. Example of different transformations on the registration for the volunteer study in Fig. 2: after (a) rigid, (b) affine, and (c) nonrigid registration. The corresponding difference images are shown in (d)–(f).


Table I summarizes the results of the registration quality of the volunteer datasets in terms of squared sum of intensity differences (SSD) and correlation coefficient (CC) for the different transformation models. The results clearly show that the registrations which are based on rigid or affine transformations improve the correlation between the images before and after motion. However, both transformation models perform significantly worse than the proposed nonrigid transformation model. The results also show that the nonrigid registration performs better as the resolution of the control point mesh of the spline-based FFD increases. While a control point spacing of 20 mm yields already improved correlation compared to affine transformations, a control point spacing of 15 or 10 mm yields even higher correlation. The main reason for this is the increased flexibility of the spline-based FFD to describe local deformations of the breast as the number of control points increases. 

In addition we performed a second experiment in which we wanted to assess the ability of the algorithm to correct for different degrees of motion. The imaging protocol consists of six consecutive 3-D MR scans of two volunteers, using the same image acquisition parameters as described earlier. Between each scan the volunteers were asked to move by a different amount. The amount of motion the volunteers were asked to simulate was: 1) no movement, 2) cough, 3) move head, 4) move arm, and 5) lift out of coil and back. As before, we compared rigid, affine, and nonrigid registration with no registration. The results are summarized in Figs. 4 and 5. 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/800cdd433586d57f3f0bdf9ba469429382454bc0367aa84a869fa1f7ba499181.jpg)



Fig. 4. Comparison of the registration error in terms of SSD for different degrees of volunteer motion. (a) No voluntary movement. (b) Cough. (c) Move head. (d) Move arm. (e) Lift out of coil and back.


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/6a7d60ba9112bde5fd0884f109f3feb6598f45e3c9ba44f596337b1144219c1f.jpg)



Fig. 5. Comparison of the registration error in terms of CC for different degrees of volunteer motion. (a) No voluntary movement. (b) Cough. (c) Move head. (d) Move arm. (e) Lift out of coil and back.


Fig. 4 compares the registration error in terms of SSD for the different degrees motion: In the case of no movement, all registration techniques provide a very similar improvement, compared to no registration. However, in all other cases the nonrigid registration performs better than rigid or affine registration. Furthermore, the nonrigid registration performs better at a control point spacing of 10 mm than at 20 or 

15 mm. A similar observation can be made by comparing the correlation coefficient (CC) in Fig. 5 between the images with and without registration. 

## B. Patient Data

We have also applied the algorithm to contrast-enhanced MR images from a group of eight different patients. For the patient studies, a sequence of six 3-D scans was used with $\mathrm { T R } = 1 2 \ \mathrm { m s } , \mathrm { T E } = 5 \ \mathrm { m s }$ , flip angle 35 , FOV mm, and axial slice orientation. The MR images were acquired on a 1.5-T Siemens Vision MR system with Gd-DTPA (Magnevist, Schering) contrast enhancement. The images have a size of $2 5 6 ~ \times ~ 2 5 6$ voxels and a spatial resolution of $1 . 3 7 \times 1 . 3 7$ 4.2 mm. A typical dataset contains approximately 30–40 slices, depending on the size of the breast. The time interval between the individual 3-D scans of the postcontrast sequence is approximately one minute. However, since most of the motion occurs immediately after the injection of the contrast agent, we have used only the first image of the postcontrast sequence. 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/ef79b815815afdc53935b4dca874ae4cd5c52db60c183155467e1f2e5321f48c.jpg)



(a)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/240dfb54e7d178239bd5977656eb7bd0d4019edb94ec9f4d0b4c58fdaac29d78.jpg)



(b)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/32ae2f7b9ae12e4f1ab971f96ece9ce84bcd8c472039fe28f799f7619cd7279b.jpg)



(c)



Fig. 6. Example of misregistration in a contrast-enhanced patient study. (a) Before injection of the contrast medium. (b) After injection of the contrast medium. (c) After subtraction of (a) and (b) without registration.


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/d1120683a61a550c1f5cafb5980ed78dc4cf77ea345256e26a03a4edf1ff61dc.jpg)



(a)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/e4fcd213a03f6ba59777bb7ec739270d018ca36846c17ec7ffe4a72d82e228c5.jpg)



(b)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/f361819af2ec179c738b79d6ab65f6dd18ebf9c7f6151ee8e6fb32acac4ac4ee.jpg)



(c)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/2efb6baf0d5753cc6c1a7ef90d83c9611bdcaeb415a2e7285477bd772d6126e1.jpg)



(d)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/1a0b162a68a9255e788b83072e4b3e0e5da6a22b824d103d2d5b5aaeb281332c.jpg)



(e)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/5f817db511bab0240a733caee58c44e05d68281fe23efc11a43a244f5400aa7d.jpg)



(f)



Fig. 7. Example of different transformations on the registration for the patient study in Fig. 6. (a) After rigid. (b) After affine. (c) After nonrigid registration. The corresponding difference images are shown in (d)–(f).


To assess the registration quality in the patient datasets, we asked two clinical radiologists to assess the images visually and to rank them according to their quality (where the lowest rank corresponds to the best quality). We compared no registration as well as the following three registration techniques: 1) rigid, 2) affine, and 3) the proposed nonrigid registration technique. For the nonrigid registration technique we used a control point spacing of 10 mm, since this has provided the best results in the volunteer experiments. The radiologists were presented with the pre-contrast images, the postcontrast images, and the corresponding difference images in a blinded fashion. The results of the ranking and significance tests for all pairwise multiple comparison procedures are summarized in Table II. In 94% of the cases, both radiologists ranked the nonrigid registration technique as the best technique. In the remaining 6% of the cases, there was very little motion between the pre- and postcontrast images so that all registration techniques ranked equally well. The table also shows that there is little difference in the ranking between the rigid and affine registration techniques. 

![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/c28a0c2d11a0097fb271c8548d2c4dbdca441adec6010ec878661862df7eb075.jpg)



(a)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/451810b0755323ee8f96be9b4728f052c492a808d812b6cb4718ac3d26ed34c6.jpg)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/49e9e218629b32a379cdadb6acbb4e9865ea1249bf69aa12918803253da24420.jpg)



(a)



(b)


![image](https://cdn-mineru.openxlab.org.cn/result/2026-10-04/0a83b855-1f54-49db-ad56-f10d14e111b8/42fa16da243231d088963306724c8241bddbf560b25761f0747f5808ff3cef7c.jpg)



(b)



Fig. 8. A MIP of the difference images of the patient study in Fig. 6. (a) Without registration. (b) With rigid. (c) With affine. (d) With nonrigid registration. The tumor can be recognized after registration with all three techniques, but is most clearly visible in (d).



TABLE I



COMPARISON OF THE AVERAGE REGISTRATION ERROR OF THE VOLUNTEER STUDIES IN TERMS OF SQUARED SUM OF INTENSITY DIFFERENCES (SSD) AND CORRELATION COEFFICIENT (CC) FOR DIFFERENT TYPES OF TRANSFORMATION. THE SPLINE-BASED FFD HAS BEEN EVALUATED AT A CONTROL POINT SPACING OF 20, 15, AND 10 mm


<table><tr><td>Registration</td><td>SSD (mean)</td><td>SSD (variance)</td><td>CC</td></tr><tr><td>No registration</td><td>38.52</td><td>53.90</td><td>0.8978</td></tr><tr><td>Rigid</td><td>23.63</td><td>33.38</td><td>0.9604</td></tr><tr><td>Affine</td><td>21.38</td><td>29.84</td><td>0.9689</td></tr><tr><td>Affine + FFD (20mm)</td><td>14.35</td><td>23.43</td><td>0.9877</td></tr><tr><td>Affine + FFD (15mm)</td><td>13.28</td><td>20.91</td><td>0.9895</td></tr><tr><td>Affine + FFD (10mm)</td><td>12.53</td><td>19.25</td><td>0.9905</td></tr></table>

An example of a pre- and postcontrast enhanced image of a patient data set without registration is shown in Fig. 6. The difference image shows a substantial amount of motion artifacts, due to considerable patient movement after the injection of the contrast agent. Fig. 7 shows the postcontrast enhanced image and the corresponding difference images after rigid, affine, and nonrigid registration. The results demonstrate that all three registrations techniques lead to a significantly improved localization of the uptake of contrast agent, compared to the difference image in Fig. 6(c). The tumor is clearly visible in all three difference images, but is best defined in the difference image with nonrigid registration. This can be verified by inspecting a 3-D reconstruction of the difference image in the form of a maximum intensity projection (MIP). Fig. 8(a) 


TABLE II



VISUAL ASSESSMENT AND RANKING OF THE REGISTRATION QUALITY IN THE PATIENT DATASETS BY TWO RADIOLOGISTS (WHERE THE LOWEST RANK CORRESPONDS TO THE BEST QUALITY)


<table><tr><td colspan="2">Registration</td><td colspan="3">Ranking</td></tr><tr><td>A</td><td>B</td><td><eq>\mathrm{A} &lt; \mathrm{B}</eq></td><td><eq>\mathrm{A} = \mathrm{B}</eq></td><td><eq>\mathrm{A} &gt;\mathrm{B}</eq></td></tr><tr><td>Rigid</td><td>No registration</td><td>78 %</td><td>22 %</td><td>-</td></tr><tr><td>Affine</td><td>No registration</td><td>84 %</td><td>16 %</td><td>-</td></tr><tr><td>Affine + FFD</td><td>No registration</td><td>94 %</td><td>6 %</td><td>-</td></tr><tr><td>Affine</td><td>Rigid</td><td>13 %</td><td>78 %</td><td>9 %</td></tr><tr><td>Affine + FFD</td><td>Rigid</td><td>94 %</td><td>6 %</td><td>-</td></tr><tr><td>Affine + FFD</td><td>Affine</td><td>94 %</td><td>6 %</td><td>-</td></tr></table>

shows a MIP reconstruction, viewed from the positive direction, without registration. The misregistration artifacts make a interpretation of the reconstruction very difficult. In the MIP reconstruction after rigid and affine registration in Fig. 8(b) and (c), the tumor conspicuity is improved but there is still a significant amount of misregistration artifacts visible, due to motion of the chest wall and skin. Finally, the MIP reconstruction after nonrigid registration in Fig. 8(d) shows a much improved definition of the tumor and a significant reduction of the misregistration artifacts. This confirms that the proposed nonrigid registration algorithm can eliminate misregistration artifacts while preserving enhancing regions. 

## IV. DISCUSSION

We have developed a fully automated algorithm for the nonrigid registration of 3-D breast MRI based on normalized mutual information. The algorithm uses a nonrigid transformation model to describe the motion of the breast in dynamic MR images. The proposed combination of affine transformations and spline-based FFD’s provides a high degree of flexibility to model the motion of the breast. In contrast to physics-based deformation models [30], the algorithm makes no assumptions about the elastic properties of the breast tissue. Even though physics-based deformation models might seem an attractive alternative, for example to model additional constraints such as incompressibility, they are usually difficult to evaluate and verify. Moreover, the elastic properties of the breast tissues can vary significantly across patients and with age, which renders the application of such models difficult. 

The experimental results have shown that the nonrigid registration of 3-D breast MRI can reduce motion artifacts between images significantly. The results have also demonstrated that in many cases rigid or affine registration techniques are not sufficient to correct motion in 3-D breast MRI. In some of the difference images a small amount of structure is visible, even after nonrigid registration. This may be caused by partial volume effects, which are more pronounced for acquisitions with poor resolution in the slice direction. In future screening studies a significant improvement of the image resolution is envisaged which will reduce partial volume effects further. 

The registration of these images currently takes between 15–30 min of CPU time on a Sun Ultra 10 workstation, which makes routine application in a clinical environment possible. We have also demonstrated the applicability of the algorithm to the motion correction in contrast-enhanced MRI. However, further work is needed to assess and evaluate the impact of the algorithm for the detection and diagnosis of breast cancer, which is the topic of a forthcoming paper [31]. Future work will involve the application of the proposed registration algorithm to data from the MRC-supported U.K. study of MRI as a method of screening women at genetic risk of breast cancer. 

## ACKNOWLEDGMENT

The authors wish to thank Dr. E. Denton, Consultant Radiologist at King’s Healthcare Trust, Dr. S. Rankin, Consultant Radiologist at Guy’s and St. Thomas NHS Trust Hospital, and Dr. A. Padhani, Consultant Radiologist at Royal Marsden Hospital, for their enthusiastic support. They would also like to thank Dr. H. Fischer, Siemens (Erlangen) for supplying acquisition sequences for the MRI measurements and the Advisory Group of the UK MR Breast Screening Study for the measurement protocol. 

## REFERENCES



[1] “Incidence of and mortality from cancers of the lung, skin, breast and cervix,” Office of Nat. Stat., London, U.K., Monitor MB1 96/2, 1996. 





[2] J. C. Weinreb and G. Newstead, “MR imaging of the breast,” Radiology, vol. 196, pp. 593–610, 1995. 





[3] S. H. Heywang-Kobrunner and R. Beck, ¨ Contrast-Enhanced MRI of the Breast. Berlin, Germany: Springer-Verlag, 1995. 





[4] C. S. Zuo, A. P. Jiang, B. L. Buff, T. G. Mahon, and T. Z. Wong, “Automatic motion correction for breast MR imaging,” Radiology, vol. 198, no. 3, pp. 903–906, 1996. 





[5] R. Kumar, J. C. Asmuth, K. Hanna, J. Bergen, C. Hulka, D. B. Kopans, R. Weisskoff, and R. Moore, “Application of 3D registration for detecting lesions in magnetic resonance breast scans,” in Proc. SPIE Medical Imaging 1996: Image Processing, Newport Beach, CA, Feb. 1996, vol. 2710, pp. 646–656. 





[6] H. Fischer, M. Otte, C. Ehritt–Braun, S. Peschl, and J. Henning, “Local elastic motion correction in MR mammography,” in Proc. Int Soc. Magnetic Resonance Medicine, 1998, vol. 1, p. 725. 





[7] P. Hayton, M. Brady, L. Tarassenko, and N. Moore, “Analysis of dynamic MR breast images using a model of contrast enhancement,” Med. Image Anal., vol. 1, no. 3, pp. 207–224, 1997. 





[8] J. B. A. Maintz and M. A. Viergever, “A survey of medical image registration,” Med. Image Anal., vol. 2, no. 1, pp. 1–36, 1998. 





[9] C. Studholme, D. L. G. Hill, and D. J. Hawkes, “Multiresolution voxel similarity measures for MR-PET registration,” in Information Processing Medical Imaging: Proc. 14th Int. Conf. IPMI’95, 1995, pp. 287–298. 





[10] A. Collignon, F. Maes, D. Delaere, D. Vandermeulen, P. Seutens, and G. Mar.al, “Automated multimodality image registration using information theory,” in Information Processing Medical Imaging: Proc. 14th Int. Conf. IPMI’95, 1995, pp. 263–274. 





[11] P. Viola, “Alignment by maximization of mutual information,” Ph.D. dissertation, Massachusetts Inst. Technol., Cambridge, MA, 1995. 





[12] C. Studholme, D. L. G. Hill, and D. J. Hawkes, “Automated 3-D registration of MR and CT images of the head,” Med. Image Anal.s, vol. 1, no. 2, pp. 163–175, 1996. 





[13] C. Studholme, D. L. G. Hill, and D. J. Hawkes, “Automated 3D registration of MR and PET brain images by multi-resolution optimization of voxel similarity measures,” Med. Phys., vol. 24, no. 1, pp. 25–35, 1997. 





[14] C. Studholme, D. L. G. Hill, and D. J. Hawkes, “An overlap invariant entropy measure of 3D medical image alignment,”Pattern Recognit., vol. 32, no. 1, pp. 71–86, 1998. 





[15] F. Maes, A. Collignon, D. Vandermeulen, G. Marechal, and R. Suetens, “Multimodality image registration by maximization of mutual information,” IEEE Trans. Med. Imag., vol. 16, pp. 187–198, Mar. 1997. 





[16] D. L. Collins, A. C. Evans, C. Holmes, and T. M. Peters, “Automatic 3D segmentation of neuro-anatomical structures from MRI,” in Information Processing Medical Imaging: Proc. 14th Int. Conf. IPMI’95, 1995, pp. 139–152. 





[17] J. P. Thirion, “Image matching as a diffusion process: An analogy with Maxwell’s demons,” Medical Image Analysis, vol. 2, no. 3, pp. 243–260, 1998. 





[18] G. E. Christensen, M. I. Miller, J. L. Mars, and M. W. Vannier, “Automatic analysis of medical images using a deformable textbook,” Computer Assisted Radiology. Berlin, Germany: Springer-Verlag, June 1995, pp. 146–151. 





[19] M. Bro-Nielsen, “Fast fluid registration of medical images,” in Proc. 4th International Conference Visualization in Biomedical Computing VBC’96, 1996, pp. 267–276. 





[20] C. R. Meyer, J. L. Boes, B. Kim, P. H. Bland, K. R. Zasadny, P. V. Kison, K. Koral, K. A. Frey, and R. L. Wahl, “Demonstration of accuracy and clinical versatility of mutual information for automatic multimodality image fusion using affine and thin-plate spline warped geometric deformations,” Medical Image Analysis, vol. 1, no. 3, pp. 195–207, 1997. 





[21] R. Szeliski and S. Lavallee, “Matching 3-D anatomical surfaces with ´ nonrigid deformations using octree-splines,” in IEEE Workshop on Biomedical Image Analysis, 1994, pp. 144–153. 





[22] S. Lee, G. Wolberg, K.-Y. Chwa, and S. Y. Shin, “Image metamorphosis with scattered feature constraints,” IEEE Trans. Visualization Comput. Graph., vol. 2, pp. 337–354, Oct. 1996. 





[23] S. Lee, G. Wolberg, and S. Y. Shin, “Scattered data interpolation with multilevel B-splines,” IEEE Trans. Visualization Comput. Graph., vol. 3, pp. 228–244, July 1997. 





[24] E. Bardinet, L. D. Cohen, and N. Ayache, “Tracking and motion analysis of the left ventricle with deformable superquadrics,” Med. Image Anal., vol. 1, no. 2, pp. 129–149, 1996. 





[25] F. L. Bookstein, “Principal warps: Thin-plate splines and the decomposition of deformations,” IEEE Trans. Pattern Anal. Machine Intell., vol. 11, pp. 567–585, June 1989. 





[26] M. H. Davis, A. Khotanzad, D. P. Flamig, and S. E. Harms, “A physicsbased coordinate transformation for 3-D image matching,” IEEE Trans. Med. Imag., vol. 16, no. 3, pp. 317–328, May 1997. 





[27] D. R. Forsey and R. H. Bartels, “Hierarchical B-spline refinement,” ACM Trans. Comput. Graph., vol. 22, no. 4, pp. 205–212, 1988. 





[28] G. Wahba, “Spline models for observational data,” Soc. Industr. Applied Math., 1990. 





[29] J. B. West, J. M. Fitzpatrick, M. Y. Wang, B. M. Dawant, C. R. Maurer, Jr., R. M. Kessler, R. J. Maciunas, C. Barillot, D. Lemoine, A. Collignon, F. Maes, P. Suetens, D. Vandermeulen, P. A. van den Elsen, S. Napel, T. S. Sumanaweera, B. Harkness, P. F. Hemler, D. L. G. Hill, D. J. Hawkes, C. Studholme, J. B. A. Maintz, M. A. Viergever, G. Malandain, X. Pennec, M. E. Noz, G. Q. Maguire, Jr., M. Pollack, C. A. Pelizzari, R. A. Robb, D. Hanson, and R. P. Woods, “Comparison and evaluation of retrospective intermodality image registration techniques,” J. Comput. Assisted Tomogr., vol. 21, pp. 554–566, 1997. 





[30] P. J. Edwards, D. L. G. Hill, J. A. Little, and D. J. Hawkes, “A threecomponent deformation model for image-guided surgery,” Med. Image Anal., vol. 2, no. 4, pp. 355–367, 1998. 





[31] E. R. E. Denton, L. I. Sonoda, D. Rueckert, S. C. Rankin, C. Hayes, M. Leach, D. L. G. Hill, and D. J. Hawkes, “Comparison and evaluation of rigid and nonrigid registration of breast MR images,” J. Comput. Assisted Tomogr., 1999, to be published. 

