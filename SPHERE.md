## Introduction
Spatial PHenotype Ecosystem Relationship (SPHERE) is a computational framework designed for the integrative analysis of spatial transcriptomic data across a cohort of tissue samples. It quantitatively characterizes the preferential localization, spatial co-occurrence, and contextual relationships of distinct cellular features—such as cell types, functional states, and molecular pathways—within the complex architecture of a tissue map. It can integrate data from multiple samples to identify shared and conserved spatial patterns that may be obscured in individual analyses. This integration enhances the statistical power to detect subtle yet biologically significant spatial relationships, such as the specific enrichment of a cell state within a particular tissue layer or its consistent proximity to another cellular feature. 

Specifically, for a primary object of interest (Object a), SPHERE evaluates its spatial relationship with a target object (Object b) by computationally simulating the displacement of Object b in eight cardinal directions across varying step sizes. At each step, SPHERE calculates the Jaccard index to quantify the overlap of spatial spots between the two objects. The change in the Jaccard index (ΔJaccard) relative to the original state for every direction and step is computed. The resulting profile of ΔJaccard values is used to classify the spatial relationship, such as co-localizing, approaching, or distant (see Methods).The algorithm characterizes this relationship by identifying the maximum and minimum ΔJaccard values across all displacements. These extreme values define a vector for each step that encapsulates the directional tendency of spatial overlap change. A vector oriented towards quadrant 3 (Q3), where the maximum ΔJaccard decreases, indicates that Object b is initially near the core of Object a. Conversely, a vector oriented towards quadrant 4 (Q4) or even quadrant 1 (Q1), where the maximum or minimum ΔJaccard increases, suggests Object b originates at the periphery of or outside Object a. The magnitude (length) of this vector reflects the degree of spatial spot sharing, indicating the strength of the spatial association. 

To quantitatively evaluate the spatial associations among diverse cellular components, SPHERE reduces the multidimensional vector representations into a simplified univariate metric (i.e., projected score). This reduction is achieved by orthogonally projecting the computed vectors onto the diagonal axis of the coordinate system defined by the minimum and maximum ΔJaccard values. The rationale for this projection stems from the inherent mathematical property that the maximum ΔJ (plotted on the x-axis) is always greater than or equal to the minimum ΔJ (on the y-axis) for any given step, ensuring all vectors reside in the bottom-right half-plane relative to the diagonal. 

## Installation

```{r}
renv::init('.')

# install and load SPHERE
renv::install('woolingxiang/SPHERE')
library(SPHERE)

# install and load Seurat
renv::install('Seurat@4.2.0')
library(Seurat)

renv::snapshot(type='all')
```

## Explore spatial relationship between molecules
#### load data for analysis: 
```{r}
# loading Seurat objects
objs = readRDS('./spatialSeuratObjs.RDS')

# a list with five objects
mode(objs); length(objs)
```
_'list'_

_5_

#### here, we explore the spatial Seurat objects into two modes:
```{r}
# explore in a single object
paste0('mode 1: init ',date())
rs1 = spatial_vector(objs[[1]],target='PTPRZ1',features=c('HIF1A','CD68','MAG','CCL8','CCL2'),stat=TRUE)
paste0('mode 1: end ',date())

# explore in a collection of objects
paste0('mode 2: init ',date())
rs2 = spatial_vectorX(objs,target='PTPRZ1',features=c('HIF1A','CD68','MAG','CCL8','CCL2'))
paste0('mode 2: end ',date())
```

#### take a view of vectors in two modes:
```{r}
par(mfrow=c(1,2))

# visualize vectors in a single object
spatial_vecPlot(rs1,projected=T)

# visulize the summarized vectors in a collection of objects
spatial_vecPlot(rs2,projected=T)
```
<img width="600" height="275" alt="image" src="https://github.com/user-attachments/assets/357a63fa-027f-4fba-b0ea-d802e998665a" />

#### take a view of the projected scores and magnitude values for each vectors:
```{r}
# take a view 
head(rs2$projected.score)
head(rs2$vector.len)
```
_CCL2: -0.08053 CCL8: -0.00105 CD68: -0.01541 HIF1A: -0.13408 MAG: -0.02612_

_HIF1A: 0.21536270130277 CD68: 0.0759970654000423 MAG: 0.0750123251377145 CCL8: 0.0114970604309145 CCL2: 0.137470684939173_
```{r}
# visualize the summarized projected scores and magnitude values
spatial_magPlot(rs2)
```
<img width="450" height="220" alt="image" src="https://github.com/user-attachments/assets/37f261f1-8c99-4013-b712-3e39fbfc85ab" />

#### transform spatial map: 
```{r}
# a reference
SpatialPlot(objs[[1]],features = 'PTPRZ1')
```
<img width="260" height="300" alt="image" src="https://github.com/user-attachments/assets/c4b417d2-9ecb-4419-953d-d22e74992556" />

```{r}
par(mfrow=c(1,2))

# original map
sa1 = spatial_adjust(objs[[1]],feature='PTPRZ1',plot=T)

# transformed map: rotate 0 degree, with vertical mirror
# rotate_mirror: a vector of two elements controlling image transformation. 
# The first element (rotate) is the rotation angle in degrees, valid values are 0, 90, 180, or 270. 
# The second element (mirror) is a character specifying mirroring: 'Y' for yes, 'N' for no.  
sa1 = spatial_adjust(objs[[1]],feature='PTPRZ1',rotate_mirror = c(0,'Y'),plot=T)
```
<img width="660" height="300" alt="image" src="https://github.com/user-attachments/assets/73c6c976-444e-4eb4-b609-a11c66fafdc1" />

#### take a view of two specified molecules in spatial map: 
```{r}
par(mfrow=c(2,2))

# create two spatial_adjust objects with two specified molecules
sa1 = spatial_adjust(objs[[1]],feature='PTPRZ1',rotate_mirror = c(0,'Y'),plot=T)
sa2 = spatial_adjust(objs[[1]],feature='MAG',rotate_mirror = c(0,'Y'),plot=T)

# distribution of two molecules in spatial map
sc = spatial_cordstat(sa1,sa2,plot=T,plot_bin=T,min.cutoffs=NULL,cord_mov = NULL)
```
<img width="660" height="660" alt="image" src="https://github.com/user-attachments/assets/cf0c56df-3558-405e-9260-f00e2d919cb7" />



## Explore spatial relationship between gene sets

#### prepare gene sets and perform enrichment analysis: 
```{r}
cellmarkers = list(malignant = c('PTPRZ1','SOX2','EGFR'),  
                   BMDM = c('FPR3','ITGA4','TGFBI','KYNU','S100A11','IFITM2'), 
                   tnkcell = c('PTPRC','CD3D','CD3E','CD8A','CD4','KLRD1','NCAM1'),
                   endo = c('PECAM1','VWF','CLDN5','CDH5'))

# calculating enrichment score for each gene set. You can also apply other tools, such as GSVA, ssGSEA, etc.
for(i in 1:length(objs)) objs[[i]] = AddModuleScore(objs[[i]],cellmarkers,name = names(cellmarkers), seed=666, nbin = 10)

cellmarker_mateName = paste0(names(cellmarkers),1:length(cellmarkers)); cellmarker_mateName
```
_'malignant1' 'BMDM2' 'tnkcell3' 'endo4'_

#### here, we explore the spatial Seurat objects with gene sets:
```{r}
# explore in a collection of objects
paste0('init: ',date())
rs3 = spatial_vectorX(objs,target='HIF1A',features=c('malignant1','BMDM2','tnkcell3','endo4'))
paste0('end: ',date())

# visulize the summarized vectors in a collection of objects
spatial_vecPlot(rs3,projected=T)
```
<img width="320" height="320" alt="image" src="https://github.com/user-attachments/assets/75f1a990-ef53-4e24-9383-21cc2269c26b" />

#### take a view of the projected scores and magnitude values for each vectors:
```{r}
# take a view 
head(rs3$projected.score)
head(rs3$vector.len)
```
_BMDM: 20.01036 endo4: 0.06075 malignant1: -0.11153 tnkcell3: -0.0242_

_malignant1: 0.177133523638501 BMDM2: 0.0760189344782258 tnkcell3: 0.0689952652874474 endo4: 0.123683912971871_

```{r}
# visualize the summarized projected scores and magnitude values
spatial_magPlot(rs3)
```
<img width="450" height="220" alt="image" src="https://github.com/user-attachments/assets/2a75100b-951f-4ca2-a5f9-7bc5a89cdfeb" />

#### take a view of two specified features in spatial map:
```{r}
par(mfrow=c(2,2))

# create two spatial_adjust objects with two specified molecules
sa1 = spatial_adjust(objs[[1]],feature='malignant1',rotate_mirror = c(0,'Y'),plot=T)
sa2 = spatial_adjust(objs[[1]],feature='MAG',rotate_mirror = c(0,'Y'),plot=T)

# distribution of two molecules in spatial map
tonull = spatial_cordstat(sa1,sa2,plot=T,plot_bin=T,min.cutoffs=NULL,cord_mov = NULL)
```
<img width="660" height="660" alt="image" src="https://github.com/user-attachments/assets/93debd07-8874-4e1f-9c50-4d4ee75dc80e" />


