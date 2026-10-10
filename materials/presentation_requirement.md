# FFD 配准

## 1. 基础知识要点

- 配准概念和实现配准的框架.  
  参考文献: `庄吓海博士论文-4.2-registration-framework.md`
- 形变配准的综述 (参考时间为 $20\sim 50$ 分钟).  
  参考文献: `2013_Paragios_Deformable_Medical_Image_Registration_A_Survey.md`  
  bending energy 等概念、定义和公式.



## 2. 理论方法要点

- 详细讲解 free-form deformation (FFD) 形变配准.  
  参考文献: 
  - (SSD + FFD) `2003_Kybic_Fast_Parametric_Elastic_Image_Registration.md`  
  - (NMI + FFD) `1999_Rueckert_Nonrigid_Registration_Using_Free-Form_Deformations_Application_to_Breast_MR_Images.md`
- 讲解 FFD 改进版本.  
  参考文献:
  - `2001_Schnabel_A_Generic_Framework_for Non-rigid_Registration_Based_on_Non-uniform_Multi-level_Free-Form_Deformations.md`
  - `2006_Rueckert_Diffeomorphic_Registration_Using_B-Splines.md`
  - (optional) `2000_Choi_Injectivity_Conditions_of_2D_and_3D_Uniform_Cubic_B-Spline_Functions.md`



## 3. 代码实现要点

- 实现 FFD 配准 (二选一).
  - (SSD + FFD) `2003_Kybic_Fast_Parametric_Elastic_Image_Registration.md`  
  - (NMI + FFD) `1999_Rueckert_Nonrigid_Registration_Using_Free-Form_Deformations_Application_to_Breast_MR_Images.md`

- 数据.
  - 自行下载三维医学图像.

