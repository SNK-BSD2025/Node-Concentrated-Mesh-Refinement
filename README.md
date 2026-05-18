# Node-Concentrated Mesh Refinement Framework for Urban Flood Modelling

## Overview

This repository contains a Python-based mesh quality screening and parameter recommendation framework developed for node-concentrated mesh generation in coupled 1D–2D urban flood modelling applications.

The framework is specifically designed for unstructured triangular meshes generated in software such as:

- BlueKenue
- Triangle
- AutoMesh
- Other triangular mesh generators supporting localized refinement

The methodology was developed to address mesh refinement challenges associated with irregularly distributed stormwater drainage (SWD) junctions in urban drainage systems.

Traditional mesh refinement approaches are generally intended for:
- rivers,
- canals,
- ponds,
- boundaries,
- topographic gradients,
- or predefined regions of interest.

However, they are not specifically designed for localized refinement around irregularly distributed SWD junctions where surface–drainage interaction occurs.

When strong local refinement is introduced near SWD junctions without systematic parameter control, the generated mesh often contains:
- highly skewed triangles,
- extremely small or large angles,
- recursive local refinement,
- excessive mesh density,
- and poor element transition.

These issues may lead to:
- unstable mesh topology,
- excessive computational cost,
- poor interpolation consistency,
- and unreliable coupled 1D–2D hydraulic simulations.

This framework provides:
1. Mesh quality evaluation,
2. SWD-node-connected edge analysis,
3. Triangle angle quality assessment,
4. Local growth-ratio screening,
5. Cell-count-based parameter scaling,
6. Iterative recommendation of mesh-generation parameters for subsequent BlueKenue mesh generation trials.

The framework does not directly regenerate the mesh. Instead, it evaluates an existing mesh and recommends improved mesh-generation parameters for the next iteration.

---

# Repository Structure

project/
│
├── Node_Concentrated_mesh_optimization-Pravas
├── requirements.txt
├── LICENSE
├── CITATION.cff
├── README.md
│
├── input_data/
│   ├── mesh_file.t3s
│   └── junctions_for_mesh_optimization.csv
│
└── mesh_quality_results/

---

# Methodology

The workflow follows an iterative node-concentrated mesh refinement philosophy:

1. Generate an initial unstructured triangular mesh in BlueKenue.
2. Import SWD junctions as hard points.
3. Apply local refinement if needed inside the domain. 
4. Export the generated mesh.
5. Evaluate mesh quality using this framework.
6. Modify mesh-generation parameters based on the recommendation.
7. Regenerate the mesh in BlueKenue.
8. Repeat until all quality criteria are satisfied.

The framework evaluates:
- SWD-connected edge lengths,
- triangle angle quality,
- local edge growth ratio,
- domain edge-size consistency,
- and total mesh cell count.

---

# Main Features

## 1. SWD Node-Concentrated Edge Screening

Only edges directly connected to SWD junction nodes are evaluated.

This is important because:
- the hydraulic interaction occurs exactly at the SWD nodes,
- and evaluating unrelated nearby elements may produce misleading results.

---

## 2. Triangle Angle Quality Assessment

The framework computes:
- minimum triangle angle,
- maximum triangle angle,
- and identifies ill-conditioned cells.

Default criteria:
- Minimum angle ≥ 33°
- Maximum angle ≤ 114°

These limits can be modified depending on modelling requirements.

---

## 3. Local Growth-Ratio Evaluation

The framework estimates the local edge-size transition ratio between adjacent elements.

Default allowable growth ratio:
- Growth ratio ≤ 1.4

---

## 4. Cell-Count-Based Parameter Scaling

The framework assumes:

Cell count ∝ 1 / edge_length²

This allows the framework to work for:
- small domains,
- large domains,
- coarse meshes,
- highly refined meshes,
- and different modelling scales.

---

# Input Files

## 1. BlueKenue Mesh File (.t3s)

The .t3s mesh must contain:
- node coordinates,
- triangular element connectivity,
- optional elevation values.

---

## 2. SWD Junction File (.csv)

Required columns:

| Column | Description |
|---|---|
| NAME | SWD junction ID |
| X | X coordinate |
| Y | Y coordinate |

Optional columns:

| Column | Description |
|---|---|
| RIMELEV | Rim elevation |
| INVERTELEV | Invert elevation |

---

# User Input Parameters

The framework asks the user to provide the mesh-generation parameters used in BlueKenue.

These are:

| Parameter | Description |
|---|---|
| Minimum edge length at SWD junctions | Local refinement size near SWD nodes |
| Maximum edge length in domain | Global mesh size |
| Minimum boundary edge length | Boundary refinement control |
| Maximum boundary edge length | Boundary coarsening control |
| Edge growth ratio | Transition rate from fine to coarse mesh |

---

# Output Files

The framework automatically creates:

mesh_quality_results/

Generated outputs:

| File | Description |
|---|---|
| element_geometry.csv | Triangle edge lengths and angles |
| all_mesh_edges.csv | All mesh edges |
| matched_swd_junction_nodes.csv | SWD node matching results |
| swd_connected_edges.csv | SWD-connected edges |
| swd_edge_violations.csv | Violating SWD-connected edges |
| bad_angle_cells.csv | Poor-quality triangles |
| mesh_quality_result.json | Mesh-quality summary |
| input_mesh_parameters.json | Input parameters |
| suggested_next_parameters.json | Suggested parameters |
| mesh_recommendations.txt | Recommendation summary |

---

# Important Assumptions

## SWD Junction Matching

SWD junctions are matched to the nearest mesh node using KD-tree nearest-neighbor search.

This assumes that:
- SWD hard points were properly enforced during mesh generation.

---

## Edge-Length Screening

Only edges directly connected to SWD nodes are evaluated.

---

## Growth-Ratio Estimation

The framework estimates local growth ratio using neighboring triangular elements.

This is an approximate geometric indicator and not the exact internal BlueKenue implementation.

---

## Cell-Scaling Relationship

The framework assumes:

Cell count ∝ 1 / edge_length²

This assumption is generally valid for triangular meshes but may vary depending on:
- mesh topology,
- local refinement intensity,
- boundary complexity.

---

# Domain-Specific Considerations

The default quality limits used in this framework were calibrated for the study area used during development.

These include:
- allowable minimum angle,
- allowable maximum angle,
- allowable growth ratio,
- reference mesh cell count.

For other domains, these values may require adjustment depending on:
- domain size,
- DEM resolution,
- drainage density,
- hydraulic complexity,
- and modelling objectives.

Users are encouraged to calibrate these criteria for their own applications.

---

# Installation

Install required Python packages:

pip install -r requirements.txt

---

# Running the Code

python Pravas_node_concentrated_mesh.py

---

# Intended Applications

This framework is intended for:
- coupled 1D–2D urban flood modelling,
- stormwater drainage interaction studies,
- node-concentrated mesh refinement,
- urban inundation modelling,
- hydraulic mesh-quality evaluation.

---


# Limitations and Scope

- This code is a mesh-quality screening and parameter recommendation tool.

- It does not create meshes directly.

- It does not automatically modify BlueKenue files.

- The user must generate the mesh in BlueKenue, run this code, update the suggested parameters, and regenerate the mesh.

- The tool checks mesh quality using cell count, triangle angles, SWD-connected edge lengths, domain edge length, and growth ratio.

- It does not interact with the hydraulic solver of the 1D–2D model.

- It helps improve mesh quality and reduce unnecessary cell growth, but it does not guarantee hydraulic solver convergence.

- Final simulation results still depend on DEM quality, drainage data quality, boundary conditions, solver settings, and the system(PC or Workstation) configuration.

---

# Author

Pravas Ranjan Pradhan
Department of Civil Engineering  
Indian Institute of Technology Madras

---

# License

This project is released under the MIT License.