# Cross-species etiologically informed stratification enables T cell receptor-based diagnosis of Parkinson's Disease

This repository contains the code and analysis pipelines for our study on TCR-based PD diagnosis using cross-species transcriptomic stratification.

## Project Overview

The project is structured into four main components:
1. **Biological Analysis**: Analysis of human TCR repertoires and mouse peripheral blood time-series transcriptomes.

2. **Cross-species Comparison**: Evaluation of transcriptomic similarity between human and mouse PD blood samples across gene-, GO-, and KEGG-level analyses.

3. **MOUSEPAD Algorithm**: A method for projecting transcriptomic signatures across species.

4. **Diagnostic Models**: Integrated TCR and RNA multimodal deep learning models for PD classification.

## Status: Ongoing Updates
*   **Data Release**: Processed human TCR embeddings are pending upload.

## Directory Structure

| Folder | Description | Related Figures |
| :--- | :--- | :--- |
| `Analysis_human/` | TCR diversity, GLIPH2 clustering, and OLGA analysis. | Fig 1, 5 |
| `Analysis_mouse/` | Time-series analysis for mouse peripheral blood samples. | Fig 2 |
| `Cross_species/` | Human vs. mouse RNA-seq similarity (GSEA, cell fraction removal). | Fig 3 |
| `MOUSEPAD/` | Implementation of the MOUSEPAD projection algorithm. | Fig 4 |
| `TCR_Model/` | Deep learning models integrating TCR and RNA data. | Fig 5 |

## Data & Resources

*   **Mouse RNA-seq**: Raw data and mouse metadata are available at the **National Genomics Data Center (NGDC)** under accession `PRJCA053816`.