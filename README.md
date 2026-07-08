## Project LaDe_DoDu_0002: Single nuclear RNA sequencing - human kidney perfusion - immune cell sub-cluster analysis

**Author:** Dr Donncha Dunican **Date:** 08-07-2026

## 1. Background

This project focuses on the impact of perfusion on donor human kidneys.\
The kidneys are isolated from the donors, situated in perfusion conditions for\
0 or 24hr followed by snRNAseq (10X GEM-X Flex 16-plex). Kidneys are treated\
with scrambled antimir or an anti-miR-21 antimir.

MicroRNA-21 (miR-21) acts as a highly context-dependent molecule in the kidney.\
In chronic conditions (e.g., fibrosis, diabetic nephropathy, and Alport\
syndrome), it is overexpressed and pathogenic, making anti-miR-21 (antimirs) a\
promising therapeutic to reduce scarring and inflammation. Conversely, in acute\
ischemia/reperfusion injury, it provides protective, anti-apoptotic benefits.

This is a follow-on study, from LaDe_DoDu_0001, where an atlas of human kidney celltypes was generated from donor kidneys.

In this study, we want to sub-cluster immune celltypes from the above atlas,\
perform a pseudobulk type analysis to obtain immune cluster markers and DEGS.

Specific goals of this study :

1)  Extract immune cells and determine cluster markers.

**Library preparation & sequencing**\

| Sample Library | Number | Barcode | Kit                              | Instrument |
|----------------|--------|---------|----------------------------------|------------|
| 24SC24         | 1      | BC001   | 10X Next-GEM Flex 4-plex library | Chromium X |
| 24AT24         | 1      | BC002   | 10X Next-GEM Flex 4-plex library | Chromium X |
| 20AT0          | 2      | BC001   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 20SC0          | 2      | BC002   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 20AT24         | 2      | BC003   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 20SC24         | 2      | BC004   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 21AT0          | 2      | BC005   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 21SC0          | 2      | BC006   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 21AT24         | 2      | BC007   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 21SC24         | 2      | BC008   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 22AT0          | 2      | BC009   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 22SC0          | 2      | BC010   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 22AT24         | 2      | BC011   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 22SC24         | 2      | BC012   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 23AT0          | 2      | BC013   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 23SC0          | 2      | BC014   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 23AT24         | 2      | BC015   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 23SC24         | 2      | BC016   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 24AT0          | 3      | BC015   | 10X Gem-X Flex 16-plex library   | Chromium X |
| 24SC0          | 3      | BC016   | 10X Gem-X Flex 16-plex library   | Chromium X |

## 2. RNA-seq samples

A total of 20 human samples were sequenced across five individual donor kidneys. For each donor samples sequenced were:

1)  0hr perfusion + scrambled anitmir.
2)  24hr perfusion + scrambled anitmir.
3)  0hr perfusion + anti-miR-21 anitmir.
4)  24hr perfusion + anti-miR-21 anitmir.

## 3. Analysis strategy

To analyse this data in the context of the deliverables, and given the\
variables (donor, time, antimir, library, kit) it was previously decided\
to integrate the data thereby minimising the effects of library (batch) and\
donor. Next, based on previous atlas kidney cell manual annotations, immune\
cells are sub-clustered and analysis for differential marker abundance.

## 4. Deliverables

The deliverables include: 1) Extract immune cells and determine cluster markers.

## 5. Analysis hardware / software

1.  Tools were run using local machine RStudio (Windows 11) or on\
    the Eddie HPC (Sun Grid Engine)

## 6. Prepare R Project Directory

Create new R project directory: M:/IRR_Data/R/LaDe_DoDu_0002/

This project is run using a Seurat conda environment on the Eddie HPC. See\
`conda_env_yml/README.txt` for details.

## 7. R scripts running order

### 7.1. Extract immune celltypes, re-cluster and determine differential markers.

Use `imm_universe.R` on HPC eddie RStudio server session.

Input: merged_library_donor.qs\

Outputs: tables and figures
