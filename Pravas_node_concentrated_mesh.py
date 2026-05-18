import math
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


# Input file location

iinput_folder = Path("input_data")

mesh_file = input_folder / "example_mesh.t3s"
junction_file = input_folder / "example_junctions.csv"

output_folder = input_folder / "mesh_quality_results"
output_folder.mkdir(exist_ok=True)


# Fixed mesh quality criteria

minimum_allowed_angle = 33.0
maximum_allowed_angle = 114.0

junction_edge_tolerance = 0.5
maximum_allowed_growth_ratio = 1.4

regular_mesh_cell_count = 82701   # Cell count of the coarse mesh used in this study.

# In this study, the coarse mesh was created using a 27 m coarse mesh size
# This produced 82701 triangular cells.
#
# This number is not fixed for all cases. It will change if:
# - the domain size is different,
# - the boundary shape is different,
# - the coarse mesh size is changed,
# - or the local refinement size near SWD junctions is changed.
#
# Therefore, users should replace this value with the cell count of their own
# coarse mesh before running the screening framework.


maximum_allowed_cell_multiplier = 3.0 


# Reading user-defined BlueKenue parameters

def get_user_mesh_parameters():

    print("\nEnter the mesh parameters used in BlueKenue")
    print("-" * 50)

    swd_min_edge = float(
        input("Minimum edge length used at SWD junctions (m): ")
    )

    domain_max_edge = float(
        input("Maximum edge length used in the domain (m): ")
    )

    boundary_min_edge = float(
        input("Minimum edge length used at boundary (m): ")
    )

    boundary_max_edge = float(
        input("Maximum edge length used at boundary (m): ")
    )

    edge_growth_ratio = float(
        input("Edge growth ratio used in BlueKenue: ")
    )

    parameters = {
        "swd_min_edge": swd_min_edge,
        "domain_max_edge": domain_max_edge,
        "boundary_min_edge": boundary_min_edge,
        "boundary_max_edge": boundary_max_edge,
        "edge_growth_ratio": edge_growth_ratio
    }

    return parameters


# Reading BlueKenue .t3s mesh

def read_t3s_mesh(t3s_file):

    with open(t3s_file, "r") as file:
        lines = [line.strip() for line in file.readlines() if line.strip()]

    node_count = None
    element_count = None
    end_header_index = None

    for i, line in enumerate(lines):

        if line.startswith(":NodeCount"):
            node_count = int(line.split()[1])

        elif line.startswith(":ElementCount"):
            element_count = int(line.split()[1])

        elif line.startswith(":EndHeader"):
            end_header_index = i
            break

    if node_count is None:
        raise ValueError("Node count not found in .t3s file")

    if element_count is None:
        raise ValueError("Element count not found in .t3s file")

    if end_header_index is None:
        raise ValueError("EndHeader not found in .t3s file")

    node_start = end_header_index + 1
    element_start = node_start + node_count

    node_records = []

    for i in range(node_start, node_start + node_count):

        parts = lines[i].split()

        x = float(parts[0])
        y = float(parts[1])

        z = np.nan

        if len(parts) >= 5:
            z = float(parts[-1])

        node_records.append({
            "node_id": i - node_start + 1,
            "x": x,
            "y": y,
            "z": z
        })

    element_records = []

    for i in range(element_start, element_start + element_count):

        parts = lines[i].split()

        element_records.append({
            "element_id": i - element_start + 1,
            "n1": int(parts[0]),
            "n2": int(parts[1]),
            "n3": int(parts[2])
        })

    nodes = pd.DataFrame(node_records)
    elements = pd.DataFrame(element_records)

    return nodes, elements


# Reading SWD junction file

def read_junctions(csv_file):

    df = pd.read_csv(csv_file)

    required_columns = ["NAME", "X", "Y"]

    for col in required_columns:

        if col not in df.columns:
            raise ValueError(f"{col} column missing in SWD junction file")

    junctions = pd.DataFrame()

    junctions["junction_id"] = df["NAME"]
    junctions["x"] = df["X"].astype(float)
    junctions["y"] = df["Y"].astype(float)

    if "RIMELEV" in df.columns:
        junctions["rim_elevation"] = df["RIMELEV"].astype(float)

    if "INVERTELEV" in df.columns:
        junctions["invert_elevation"] = df["INVERTELEV"].astype(float)

    return junctions


# Basic geometry functions

def distance(p1, p2):

    return float(np.linalg.norm(p1 - p2))


def calculate_triangle_angles(p1, p2, p3):

    a = distance(p2, p3)
    b = distance(p1, p3)
    c = distance(p1, p2)

    def angle(opposite, side1, side2):

        denominator = 2.0 * side1 * side2

        if denominator == 0:
            return np.nan

        value = (side1**2 + side2**2 - opposite**2) / denominator
        value = np.clip(value, -1.0, 1.0)

        return math.degrees(math.acos(value))

    angle_1 = angle(a, b, c)
    angle_2 = angle(b, a, c)
    angle_3 = angle(c, a, b)

    return angle_1, angle_2, angle_3


# Computing triangle edge lengths and angles

def compute_mesh_geometry(nodes, elements):

    node_dict = {
        int(row.node_id): np.array([row.x, row.y], dtype=float)
        for row in nodes.itertuples(index=False)
    }

    records = []

    for row in elements.itertuples(index=False):

        p1 = node_dict[int(row.n1)]
        p2 = node_dict[int(row.n2)]
        p3 = node_dict[int(row.n3)]

        e12 = distance(p1, p2)
        e23 = distance(p2, p3)
        e31 = distance(p3, p1)

        angle_1, angle_2, angle_3 = calculate_triangle_angles(
            p1, p2, p3
        )

        edge_values = [e12, e23, e31]
        angle_values = [angle_1, angle_2, angle_3]

        records.append({
            "element_id": int(row.element_id),

            "n1": int(row.n1),
            "n2": int(row.n2),
            "n3": int(row.n3),

            "e12": e12,
            "e23": e23,
            "e31": e31,

            "min_edge": min(edge_values),
            "max_edge": max(edge_values),

            "angle_1": angle_1,
            "angle_2": angle_2,
            "angle_3": angle_3,

            "min_angle": np.nanmin(angle_values),
            "max_angle": np.nanmax(angle_values)
        })

    return pd.DataFrame(records)


# Extracting all unique edges from triangular mesh

def extract_unique_edges(nodes, elements):

    node_dict = {
        int(row.node_id): np.array([row.x, row.y], dtype=float)
        for row in nodes.itertuples(index=False)
    }

    edge_set = set()

    for row in elements.itertuples(index=False):

        edge_set.add(tuple(sorted((int(row.n1), int(row.n2)))))
        edge_set.add(tuple(sorted((int(row.n2), int(row.n3)))))
        edge_set.add(tuple(sorted((int(row.n3), int(row.n1)))))

    records = []

    for n1, n2 in edge_set:

        p1 = node_dict[n1]
        p2 = node_dict[n2]

        edge_length = distance(p1, p2)

        records.append({
            "node_1": n1,
            "node_2": n2,
            "edge_length": edge_length
        })

    return pd.DataFrame(records)


# Matching SWD junctions to nearest mesh nodes

def match_junctions_to_mesh_nodes(nodes, junctions):

    node_points = nodes[["x", "y"]].to_numpy()
    junction_points = junctions[["x", "y"]].to_numpy()

    tree = cKDTree(node_points)

    distances, node_indices = tree.query(junction_points, k=1)

    matched_records = []

    for i in range(len(junctions)):

        node_row = nodes.iloc[int(node_indices[i])]
        junction_row = junctions.iloc[i]

        matched_records.append({
            "junction_id": junction_row["junction_id"],
            "junction_x": junction_row["x"],
            "junction_y": junction_row["y"],

            "matched_node_id": int(node_row["node_id"]),
            "matched_node_x": node_row["x"],
            "matched_node_y": node_row["y"],

            "matching_distance": float(distances[i])
        })

    return pd.DataFrame(matched_records)


# Getting only edges directly connected to SWD junction nodes

def get_swd_connected_edges(edges, matched_junctions):

    swd_node_ids = set(
        matched_junctions["matched_node_id"].astype(int).tolist()
    )

    connected_edges = edges[
        edges["node_1"].isin(swd_node_ids) |
        edges["node_2"].isin(swd_node_ids)
    ].copy()

    return connected_edges


# Estimating local growth ratio using adjacent triangle edge-size contrast

def estimate_local_growth_ratio(elements, geometry):

    element_size = {}

    for row in geometry.itertuples(index=False):

        element_size[int(row.element_id)] = float(row.max_edge)

    edge_to_elements = {}

    for row in elements.itertuples(index=False):

        tri_edges = [
            tuple(sorted((int(row.n1), int(row.n2)))),
            tuple(sorted((int(row.n2), int(row.n3)))),
            tuple(sorted((int(row.n3), int(row.n1))))
        ]

        for edge in tri_edges:

            edge_to_elements.setdefault(edge, []).append(
                int(row.element_id)
            )

    ratios = []

    for connected_elements in edge_to_elements.values():

        if len(connected_elements) == 2:

            e1, e2 = connected_elements

            h1 = element_size[e1]
            h2 = element_size[e2]

            if min(h1, h2) > 0:

                ratio = max(h1, h2) / min(h1, h2)
                ratios.append(ratio)

    if len(ratios) == 0:
        return np.nan

    return max(ratios)


# Evaluating mesh quality strictly against the criteria

def evaluate_mesh(nodes, elements, junctions, parameters):

    geometry = compute_mesh_geometry(nodes, elements)

    edges = extract_unique_edges(nodes, elements)

    matched_junctions = match_junctions_to_mesh_nodes(
        nodes,
        junctions
    )

    swd_connected_edges = get_swd_connected_edges(
        edges,
        matched_junctions
    )

    total_cells = len(elements)

    maximum_allowed_cells = (
        maximum_allowed_cell_multiplier *
        regular_mesh_cell_count
    )

    cell_count_ok = total_cells <= maximum_allowed_cells

    bad_angle_cells = geometry[
        (geometry["min_angle"] < minimum_allowed_angle) |
        (geometry["max_angle"] > maximum_allowed_angle)
    ]

    angle_quality_ok = len(bad_angle_cells) == 0

    lower_swd_edge_limit = (
        parameters["swd_min_edge"] -
        junction_edge_tolerance
    )

    upper_swd_edge_limit = (
        parameters["swd_min_edge"] +
        junction_edge_tolerance
    )

    swd_edge_violations = swd_connected_edges[
        (swd_connected_edges["edge_length"] < lower_swd_edge_limit) |
        (swd_connected_edges["edge_length"] > upper_swd_edge_limit)
    ]

    swd_edges_above_target = swd_connected_edges[
        swd_connected_edges["edge_length"] > upper_swd_edge_limit
    ]

    if len(swd_connected_edges) > 0:

        swd_min_edge_observed = swd_connected_edges["edge_length"].min()
        swd_max_edge_observed = swd_connected_edges["edge_length"].max()

    else:

        swd_min_edge_observed = np.nan
        swd_max_edge_observed = np.nan

    swd_edge_ok = len(swd_edge_violations) == 0

    observed_growth_ratio = estimate_local_growth_ratio(
        elements,
        geometry
    )

    if np.isnan(observed_growth_ratio):

        growth_ratio_ok = False

    else:

        growth_ratio_ok = (
            observed_growth_ratio <= maximum_allowed_growth_ratio
        )

    maximum_domain_edge_observed = edges["edge_length"].max()

    domain_edge_ok = (
        maximum_domain_edge_observed <= parameters["domain_max_edge"]
    )

    mesh_accepted = (
        cell_count_ok and
        angle_quality_ok and
        swd_edge_ok and
        growth_ratio_ok and
        domain_edge_ok
    )

    result = {

        "total_cells": int(total_cells),
        "maximum_allowed_cells": int(maximum_allowed_cells),
        "cell_count_ok": bool(cell_count_ok),

        "minimum_triangle_angle": float(geometry["min_angle"].min()),
        "maximum_triangle_angle": float(geometry["max_angle"].max()),
        "bad_angle_cell_count": int(len(bad_angle_cells)),
        "angle_quality_ok": bool(angle_quality_ok),

        "swd_target_edge": float(parameters["swd_min_edge"]),
        "swd_lower_limit": float(lower_swd_edge_limit),
        "swd_upper_limit": float(upper_swd_edge_limit),

        "swd_connected_edge_count": int(len(swd_connected_edges)),
        "swd_edge_violation_count": int(len(swd_edge_violations)),
        "swd_edges_above_target_count": int(len(swd_edges_above_target)),

        "swd_min_edge_observed": None
        if np.isnan(swd_min_edge_observed)
        else float(swd_min_edge_observed),

        "swd_max_edge_observed": None
        if np.isnan(swd_max_edge_observed)
        else float(swd_max_edge_observed),

        "swd_edge_ok": bool(swd_edge_ok),

        "maximum_domain_edge_observed": float(
            maximum_domain_edge_observed
        ),

        "domain_edge_ok": bool(domain_edge_ok),

        "observed_growth_ratio": None
        if np.isnan(observed_growth_ratio)
        else float(observed_growth_ratio),

        "growth_ratio_ok": bool(growth_ratio_ok),

        "mesh_accepted": bool(mesh_accepted)
    }

    return (
        result,
        geometry,
        edges,
        matched_junctions,
        swd_connected_edges,
        swd_edge_violations,
        bad_angle_cells
    )


# Suggesting all mesh parameters for the next BlueKenue iteration

def recommend_next_parameter_set(result, parameters):

    notes = []

    current_cells = result["total_cells"]
    max_cells = result["maximum_allowed_cells"]

    cell_ratio = current_cells / max_cells

    current_growth = parameters["edge_growth_ratio"]
    current_domain_edge = parameters["domain_max_edge"]
    current_boundary_min = parameters["boundary_min_edge"]
    current_boundary_max = parameters["boundary_max_edge"]
    current_swd_edge = parameters["swd_min_edge"]

    min_angle = result["minimum_triangle_angle"]
    max_angle = result["maximum_triangle_angle"]

    swd_max_edge = result["swd_max_edge_observed"]
    swd_min_edge = result["swd_min_edge_observed"]

    observed_growth_ratio = result["observed_growth_ratio"]

    angle_failed = not result["angle_quality_ok"]
    growth_failed = not result["growth_ratio_ok"]
    swd_failed = not result["swd_edge_ok"]
    cell_failed = not result["cell_count_ok"]

    suggested_growth = current_growth
    suggested_domain_edge = current_domain_edge
    suggested_boundary_min = current_boundary_min
    suggested_boundary_max = current_boundary_max
    suggested_swd_edge = current_swd_edge

    # Growth ratio correction

    if angle_failed or growth_failed:

        if current_growth > 1.4:

            suggested_growth = current_growth - 0.05

        elif current_growth > 1.2:

            suggested_growth = current_growth - 0.10

        else:

            suggested_growth = current_growth

    suggested_growth = max(1.10, suggested_growth)

    # Cell-count based domain edge correction
    # Cell number approximately varies with 1 / edge_length^2.
    # Therefore, new_edge = current_edge * sqrt(current_cells / target_cells).

    if cell_failed:

        target_cells = max_cells * 0.95

    elif angle_failed or growth_failed or swd_failed:

        target_cells = max_cells * 0.80

    else:

        target_cells = current_cells

    if target_cells > 0:

        scale_factor = math.sqrt(current_cells / target_cells)

    else:

        scale_factor = 1.0

    suggested_domain_edge = current_domain_edge * scale_factor

    # One iteration should not make an unrealistic jump.
    # This keeps the recommendation stable for small and large domains.

    lower_change_limit = current_domain_edge * 0.70
    upper_change_limit = current_domain_edge * 1.25

    suggested_domain_edge = max(
        lower_change_limit,
        min(suggested_domain_edge, upper_change_limit)
    )

    if cell_failed:

        suggested_domain_edge = min(
            suggested_domain_edge,
            current_domain_edge * 1.25
        )

    # Do not force suggested domain edge from observed maximum edge,
    # because observed maximum edge may be caused by distorted cells.

    # Boundary edge correction
    # Boundary maximum is linked to the domain edge.
    # Boundary minimum is kept lower than boundary maximum for smooth transition.

    suggested_boundary_max = suggested_domain_edge

    if angle_failed or growth_failed:

        boundary_min_ratio = 0.75

    else:

        boundary_min_ratio = 0.85

    suggested_boundary_min = suggested_boundary_max * boundary_min_ratio

    # SWD edge correction
    # The SWD local edge is kept unchanged initially.
    # It is reduced only when growth ratio is already sufficiently low
    # and cell count is close to allowable limit.

    upper_swd_limit = current_swd_edge + junction_edge_tolerance
    lower_swd_limit = current_swd_edge - junction_edge_tolerance

    if swd_max_edge is not None and swd_min_edge is not None:

        if (
            swd_max_edge > upper_swd_limit
            and suggested_growth <= 1.20
            and cell_ratio >= 0.70
        ):

            suggested_swd_edge = current_swd_edge - 1.0

        elif (
            swd_min_edge < lower_swd_limit
            and suggested_growth <= 1.20
            and cell_ratio >= 0.70
        ):

            suggested_swd_edge = current_swd_edge + 0.5

        else:

            suggested_swd_edge = current_swd_edge

    suggested_swd_edge = max(0.5, suggested_swd_edge)

    # Round values for practical BlueKenue input

    suggested_growth = round(suggested_growth, 3)
    suggested_domain_edge = round(suggested_domain_edge, 2)
    suggested_boundary_min = round(suggested_boundary_min, 2)
    suggested_boundary_max = round(suggested_boundary_max, 2)
    suggested_swd_edge = round(suggested_swd_edge, 2)

    suggested_parameters = {

        "suggested_edge_growth_ratio": suggested_growth,

        "suggested_maximum_domain_edge_length_m": suggested_domain_edge,

        "suggested_boundary_minimum_edge_length_m": suggested_boundary_min,

        "suggested_boundary_maximum_edge_length_m": suggested_boundary_max,

        "suggested_swd_junction_minimum_edge_length_m": suggested_swd_edge
    }

    notes.append(
        f"Current cell count is {current_cells}, while the allowable "
        f"maximum cell count is {max_cells}. The cell-count ratio is "
        f"{cell_ratio:.2f}."
    )

    notes.append(
        "The maximum domain edge length is suggested using cell-count "
        "scaling, not by directly using the observed maximum edge in the "
        "mesh. This avoids using distorted or isolated long edges as "
        "input parameters."
    )

    if angle_failed:

        notes.append(
            f"Angle criterion failed. Minimum angle = {min_angle:.3f} deg "
            f"and maximum angle = {max_angle:.3f} deg."
        )

    if growth_failed:

        notes.append(
            f"Observed growth ratio is {observed_growth_ratio}, which is "
            f"higher than the allowable limit of {maximum_allowed_growth_ratio}."
        )

    if swd_failed:

        notes.append(
            "SWD-connected edge criterion failed. The SWD junction edge "
            "length is kept unchanged until growth ratio and domain/boundary "
            "edge parameters are sufficiently controlled."
        )

    if result["mesh_accepted"]:

        notes.append(
            "The mesh satisfies all prescribed criteria. The same parameter "
            "values may be retained."
        )

    else:

        notes.append(
            "Use the suggested parameter set in BlueKenue, regenerate the "
            "mesh, and run this screening again."
        )

    return suggested_parameters, notes


# Main program

def main():

    parameters = get_user_mesh_parameters()

    print("\nReading BlueKenue mesh...")

    nodes, elements = read_t3s_mesh(mesh_file)

    print("Reading SWD junction file...")

    junctions = read_junctions(junction_file)

    print(f"Total mesh nodes: {len(nodes)}")
    print(f"Total triangular elements: {len(elements)}")
    print(f"Total SWD junctions: {len(junctions)}")

    print("\nEvaluating mesh quality...")

    (
        result,
        geometry,
        edges,
        matched_junctions,
        swd_connected_edges,
        swd_edge_violations,
        bad_angle_cells

    ) = evaluate_mesh(

        nodes=nodes,
        elements=elements,
        junctions=junctions,
        parameters=parameters
    )

    suggested_parameters, notes = recommend_next_parameter_set(
        result,
        parameters
    )

    print("\nMesh quality summary")
    print("-" * 40)

    print(f"Total cells: {result['total_cells']}")
    print(f"Maximum allowed cells: {result['maximum_allowed_cells']}")
    print(f"Cell count OK: {result['cell_count_ok']}")

    print(f"\nMinimum triangle angle: {result['minimum_triangle_angle']:.3f} deg")
    print(f"Maximum triangle angle: {result['maximum_triangle_angle']:.3f} deg")
    print(f"Bad angle cells: {result['bad_angle_cell_count']}")
    print(f"Angle quality OK: {result['angle_quality_ok']}")

    print("\nSWD junction connected edge check")
    print("-" * 40)

    print(f"Input SWD edge length: {result['swd_target_edge']} m")
    print(f"Allowed SWD edge range: {result['swd_lower_limit']} m to {result['swd_upper_limit']} m")
    print(f"Number of SWD connected edges checked: {result['swd_connected_edge_count']}")
    print(f"Number of violating SWD connected edges: {result['swd_edge_violation_count']}")
    print(f"Number of SWD connected edges above target: {result['swd_edges_above_target_count']}")
    print(f"Minimum observed SWD connected edge: {result['swd_min_edge_observed']}")
    print(f"Maximum observed SWD connected edge: {result['swd_max_edge_observed']}")
    print(f"SWD edge criterion OK: {result['swd_edge_ok']}")

    print("\nDomain and growth check")
    print("-" * 40)

    print(f"Maximum observed edge length in whole domain: {result['maximum_domain_edge_observed']:.3f} m")
    print(f"Domain maximum edge criterion OK: {result['domain_edge_ok']}")
    print(f"Observed local growth ratio: {result['observed_growth_ratio']}")
    print(f"Growth ratio criterion OK: {result['growth_ratio_ok']}")

    print(f"\nFINAL MESH ACCEPTED: {result['mesh_accepted']}")

    print("\nRecommendation notes")
    print("-" * 40)

    for note in notes:
        print("-", note)

    print("\nSuggested BlueKenue parameters for next iteration")
    print("-" * 40)

    print(
        "Edge growth ratio: "
        f"{suggested_parameters['suggested_edge_growth_ratio']}"
    )

    print(
        "Maximum edge length in domain: "
        f"{suggested_parameters['suggested_maximum_domain_edge_length_m']} m"
    )

    print(
        "Minimum boundary edge length: "
        f"{suggested_parameters['suggested_boundary_minimum_edge_length_m']} m"
    )

    print(
        "Maximum boundary edge length: "
        f"{suggested_parameters['suggested_boundary_maximum_edge_length_m']} m"
    )

    print(
        "Minimum edge length at SWD junctions: "
        f"{suggested_parameters['suggested_swd_junction_minimum_edge_length_m']} m"
    )

    geometry.to_csv(
        output_folder / "element_geometry.csv",
        index=False
    )

    edges.to_csv(
        output_folder / "all_mesh_edges.csv",
        index=False
    )

    matched_junctions.to_csv(
        output_folder / "matched_swd_junction_nodes.csv",
        index=False
    )

    swd_connected_edges.to_csv(
        output_folder / "swd_connected_edges.csv",
        index=False
    )

    swd_edge_violations.to_csv(
        output_folder / "swd_edge_violations.csv",
        index=False
    )

    bad_angle_cells.to_csv(
        output_folder / "bad_angle_cells.csv",
        index=False
    )

    with open(
        output_folder / "mesh_quality_result.json",
        "w"
    ) as file:

        json.dump(result, file, indent=4)

    with open(
        output_folder / "input_mesh_parameters.json",
        "w"
    ) as file:

        json.dump(parameters, file, indent=4)

    with open(
        output_folder / "suggested_next_parameters.json",
        "w"
    ) as file:

        json.dump(suggested_parameters, file, indent=4)

    with open(
        output_folder / "mesh_recommendations.txt",
        "w"
    ) as file:

        file.write("Recommendation notes\n")
        file.write("-" * 40 + "\n")

        for note in notes:
            file.write("- " + note + "\n")

        file.write("\nSuggested BlueKenue parameters for next iteration\n")
        file.write("-" * 40 + "\n")

        file.write(
            "Edge growth ratio: "
            + str(suggested_parameters["suggested_edge_growth_ratio"])
            + "\n"
        )

        file.write(
            "Maximum edge length in domain: "
            + str(suggested_parameters["suggested_maximum_domain_edge_length_m"])
            + " m\n"
        )

        file.write(
            "Minimum boundary edge length: "
            + str(suggested_parameters["suggested_boundary_minimum_edge_length_m"])
            + " m\n"
        )

        file.write(
            "Maximum boundary edge length: "
            + str(suggested_parameters["suggested_boundary_maximum_edge_length_m"])
            + " m\n"
        )

        file.write(
            "Minimum edge length at SWD junctions: "
            + str(suggested_parameters["suggested_swd_junction_minimum_edge_length_m"])
            + " m\n"
        )

    print("\nOutput files saved at:")
    print(output_folder)


if __name__ == "__main__":
    main()