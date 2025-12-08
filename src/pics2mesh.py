from PIL import Image
from scipy.interpolate import RegularGridInterpolator as RGI
from pypolydim import gedim, polydim
from pypolydim.assembler_utilities import assembler_utilities
import numpy as np
from pypolydim.export_vtk_utilities import ExportVTKUtilities
import os
from typing import List
from scipy.interpolate import griddata


def image_values(x, y, interp):
    return interp((x, y))


def points_to_image(path_img: str, x, y, values, method='linear'):
    # Opening the image and getting number of pixels per each dim
    img = Image.open(path_img)
    nx, ny = img.size

    x_max: float = nx - 1
    y_max: float = ny - 1

    # Crea una griglia regolare con proporzioni corrette
    xi = np.linspace(0, x_max, nx)
    yi = np.linspace(0, y_max, ny)
    grid_x, grid_y = np.meshgrid(xi, yi)

    # Interpola i valori
    img_data = griddata(
        points=(x.flatten(), y.flatten()),
        values=values.flatten(),
        xi=(grid_x, grid_y),
        method=method
    )

    # Capovolgi verticalmente per evitare inversione
    img_data = np.flipud(img_data)

    # Normalizza
    img_norm = img_data - np.nanmin(img_data)
    img_norm /= np.nanmax(img_norm) if np.nanmax(img_norm) != 0 else 1
    img_uint8 = (img_norm * 255).astype(np.uint8)

    # Crea immagine
    img = Image.fromarray(img_uint8, mode='L')
    return img

def post_process_solution(geometry_utilities_confi: gedim.GeometryUtilitiesConfig,
                          mesh: gedim.MeshMatricesDAO,
                          mesh_geometric_data: gedim.MeshUtilities.MeshGeometricData2D,
                          do_fs_data: polydim.pde_tools.do_fs.DOFsManager.DOFsData,
                          do_fs_data_indices: polydim.pde_tools.do_fs.DOFsManager.CellsDOFsIndicesData,
                          count_do_fs_data: assembler_utilities.CountDOFsData,
                          reference_element_data: polydim.pde_tools.local_space_pcc_2_d.ReferenceElement_Data,
                          quadrature_data,
                          cell0_ds_numeric,
                          cell0_ds_exact):
    cell2_ds_error_l2 = np.zeros([mesh.cell2_d_total_number()])
    cell2_ds_norm_l2 = np.zeros([mesh.cell2_d_total_number()])
    mesh_size = 0.0

    offset_quadrature_points = 0
    quadrature = polydim.vem.quadrature.VEM_Quadrature_2D()
    for c in range(mesh.cell2_d_total_number()):

        if not mesh.cell2_d_is_active(c):
            continue

        local_space_data = polydim.pde_tools.local_space_pcc_2_d.create_local_space(
            geometry_utilities_confi.tolerance1_d,
            geometry_utilities_confi.tolerance2_d,
            mesh_geometric_data,
            c,
            reference_element_data)


        cell2_d_internal_quadrature = quadrature.polygon_internal_quadrature(quadrature_data.reference_triangle_quadrature,
                                                                         mesh_geometric_data.cell2_ds_triangulations[c])

        basis_functions_values = polydim.pde_tools.local_space_pcc_2_d.basis_functions_values(reference_element_data,
                                                                                              local_space_data,
                                                                                              cell2_d_internal_quadrature.points,
                                                                                              polydim.vem.pcc.ProjectionTypes.pi0k)

        num_quadrature_points = cell2_d_internal_quadrature.points.shape[1]
        exact_solution_values = cell0_ds_exact[
            offset_quadrature_points:offset_quadrature_points + num_quadrature_points]

        offset_quadrature_points += num_quadrature_points

        assembler_utilities_obj = assembler_utilities()
        local_count_do_fs = assembler_utilities_obj.local_count_do_fs(2, c, [do_fs_data])

        do_fs_values = assembler_utilities_obj.global_solution_to_local_solution(2,
                                                                                 c,
                                                                                 [do_fs_data_indices],
                                                                                 count_do_fs_data,
                                                                                 local_count_do_fs,
                                                                                 cell0_ds_numeric,
                                                                                 np.array([0]))

        local_error_l2 = (basis_functions_values @ do_fs_values - exact_solution_values) ** 2
        local_norm_l2 = (basis_functions_values @ do_fs_values) ** 2

        cell2_ds_error_l2[c] = np.sum(cell2_d_internal_quadrature.weights * local_error_l2)
        cell2_ds_norm_l2[c] = np.sum(cell2_d_internal_quadrature.weights * local_norm_l2)

        if mesh_geometric_data.cell2_ds_diameters[c] > mesh_size:
            mesh_size = mesh_geometric_data.cell2_ds_diameters[c]

    error_l2 = np.sqrt(np.sum(cell2_ds_error_l2))
    norm_l2 = np.sqrt(np.sum(cell2_ds_norm_l2))

    return error_l2, norm_l2, mesh_size, cell2_ds_error_l2


def refine_mesh(refinement_utilities: gedim.RefinementUtilities,
                cell2_ds_to_refine_index,
                cell1d_s_quality_weight,
                cell1d_s_aligned_weight,
                mesh: gedim.MeshMatricesDAO):
    mesh_geometric_data: gedim.RefinementUtilities.Cell2Ds_GeometricData = refinement_utilities.refine_polygon_cell_initialize_geometric_data(
        mesh)

    for c in range(len(cell2_ds_to_refine_index)):

        cell2_ds_to_update_geometric_data: List[int] = []

        updated_cell2_ds: List[int] = []
        mesh.cell2_d_updated_cell2_ds(cell2_ds_to_refine_index[c], updated_cell2_ds)

        if len(updated_cell2_ds) > 1:
            continue

        cell2_d_to_refine_index = cell2_ds_to_refine_index[c] if len(updated_cell2_ds) == 0 else updated_cell2_ds[0]

        direction = (refinement_utilities.
                     compute_polygon_max_inertia_direction(
            mesh_geometric_data.cell2_ds.unaligned_vertices[cell2_d_to_refine_index],
            mesh_geometric_data.cell2_ds.unaligned_edges_length[cell2_d_to_refine_index],
            mesh_geometric_data.cell2_ds.centroid[cell2_d_to_refine_index],
            mesh_geometric_data.cell2_ds.inertia[cell2_d_to_refine_index]))

        cell2_d_rotation = np.identity(3)
        cell2_d_translation = np.zeros([3, 1])

        refine_check_result = (
            refinement_utilities.refine_polygon_cell_check_refinement(cell2_d_to_refine_index,
                                                                      mesh_geometric_data.cell2_ds.vertices[
                                                                          cell2_d_to_refine_index],
                                                                      direction.line_tangent,
                                                                      direction.line_origin,
                                                                      mesh_geometric_data.cell2_ds.quality,
                                                                      mesh_geometric_data.cell1_ds.aligned,
                                                                      cell1d_s_quality_weight,
                                                                      cell1d_s_aligned_weight,
                                                                      mesh_geometric_data.cell2_ds.area[
                                                                          cell2_d_to_refine_index],
                                                                      mesh_geometric_data.cell2_ds.edges_length,
                                                                      mesh_geometric_data.cell2_ds.edges_direction[
                                                                          cell2_d_to_refine_index],
                                                                      mesh))

        match refine_check_result.result_type:
            case gedim.RefinementUtilities.RefinePolygon_CheckResult.ResultTypes.split_direction_not_inside_cell2_d:
                continue
            case gedim.RefinementUtilities.RefinePolygon_CheckResult.ResultTypes.cell2_d_already_splitted:
                assert (not mesh.cell2_d_is_active(cell2_d_to_refine_index))
                continue
            case gedim.RefinementUtilities.RefinePolygon_CheckResult.ResultTypes.cell2_d_split_under_tolerance:
                continue
            case gedim.RefinementUtilities.RefinePolygon_CheckResult.ResultTypes.cell2_d_to_be_splitted:
                pass
            case _:
                raise ValueError("Refine Check result not managed")

        refine_result = refinement_utilities.refine_polygon_cell_by_direction(cell2_d_to_refine_index,
                                                                              gedim.GeometryUtilities.PolygonTypes.generic_convex,
                                                                              gedim.GeometryUtilities.PolygonTypes.generic_convex,
                                                                              mesh_geometric_data.cell2_ds.vertices[
                                                                                  cell2_d_to_refine_index],
                                                                              refine_check_result,
                                                                              cell2_d_rotation,
                                                                              cell2_d_translation,
                                                                              mesh_geometric_data.cell2_ds.edges_direction[
                                                                                  cell2_d_to_refine_index],
                                                                              False,
                                                                              mesh)

        match refine_result.result_type:
            case gedim.RefinementUtilities.RefinePolygon_Result.ResultTypes.split_direction_not_inside_cell2_d:
                continue
            case gedim.RefinementUtilities.RefinePolygon_Result.ResultTypes.cell2_d_already_splitted:
                assert (not mesh.Cell2DIsActive(cell2_d_to_refine_index))
                continue
            case gedim.RefinementUtilities.RefinePolygon_Result.ResultTypes.cell2_d_split_under_tolerance:
                continue
            case gedim.RefinementUtilities.RefinePolygon_Result.ResultTypes.split_quality_check_cell2_d_failed:
                continue
            case gedim.RefinementUtilities.RefinePolygon_Result.ResultTypes.successfull:
                pass
            case _:
                raise ValueError("Refine result not managed")

        for rnc in range(len(refine_result.new_cell2_ds_index)):
            cell2_ds_to_update_geometric_data.append(refine_result.new_cell2_ds_index[rnc])

        for e in range(len(refine_result.new_cell1_ds_index)):

            if (refine_result.new_cell1_ds_index[
                e].type != gedim.RefinementUtilities.RefinePolygon_Result.RefinedCell1D.Types.updated):
                continue

            new_neighbours_cell2_ds_index = refinement_utilities.refine_polygon_cell_update_neighbours(cell2_d_to_refine_index,
                                                                                               refine_result.new_cell1_ds_index[
                                                                                                   e].original_cell1_d_index,
                                                                                               refine_result.new_cell1_ds_index[
                                                                                                   e].new_cell0_d_index,
                                                                                               refine_result.new_cell1_ds_index[
                                                                                                   e].new_cell1_ds_index,
                                                                                               mesh_geometric_data.cell2_ds.edges_direction,
                                                                                               mesh)

            for rnc in range(len(new_neighbours_cell2_ds_index.updated_cell2_ds)):
                cell2_ds_to_update_geometric_data.append(new_neighbours_cell2_ds_index.updated_cell2_ds[rnc].new_cell2_d_index)

        refinement_utilities.refine_polygon_cell_update_geometric_data(mesh,
                                                                       cell2_ds_to_update_geometric_data,
                                                                       mesh_geometric_data)


def cell2_ds_to_refine_index_estimator(mesh, cell2_ds_squared_estimator, theta):
    estimator = cell2_ds_squared_estimator
    cell2_ds_to_refine_index = np.argsort(estimator)
    cell2_ds_to_refine_index = cell2_ds_to_refine_index[::-1]

    num_cell2_ds_to_refine = 0
    sum_squared_estimator = np.sum(cell2_ds_squared_estimator)
    partial_squared_estimator = 0.0

    for c in range(mesh.cell2_d_total_number()):

        cell2_d_index = cell2_ds_to_refine_index[c]
        if not mesh.cell2_d_is_active(cell2_d_index):
            continue

        num_cell2_ds_to_refine += 1
        partial_squared_estimator += estimator[cell2_d_index]

        if partial_squared_estimator >= theta * theta * sum_squared_estimator:
            break

    cell2_ds_to_refine_index = cell2_ds_to_refine_index[0:num_cell2_ds_to_refine]

    return cell2_ds_to_refine_index


def pics2mesh(path_img: str, tolerance1_d: float, tolerance2_d: float, mesh_max_relative_area: float,
              refinement_max_iterations: int, use_hanging_nodes: bool,
              refinement_theta: float, refinement_tolerance: float, export_path: str,
              export_refinement_to_vtu: bool):

    # Opening the image and getting number of pixels per each dim
    img = Image.open(path_img)
    x, y = img.size

    x_max: float = x - 1
    y_max: float = y - 1

    pde_domain = polydim.pde_tools.mesh.pde_mesh_utilities.PDE_Domain_2D()

    pde_domain.vertices = np.array([[0.0, x_max, x_max, 0.0],
                                    [0.0, 0.0, y_max, y_max],
                                    [0.0, 0.0, 0.0, 0.0]])

    pde_domain.area = x_max * y_max
    pde_domain.shape_type = polydim.pde_tools.mesh.pde_mesh_utilities.PDE_Domain_2D.Domain_Shape_Types.parallelogram

    info_internal = polydim.pde_tools.do_fs.DOFsManager.MeshDOFsInfo.BoundaryInfo(
        polydim.pde_tools.do_fs.DOFsManager.MeshDOFsInfo.BoundaryInfo.BoundaryTypes.none)
    info_internal.marker = 0

    boundary_info = {
        0: info_internal,
        1: info_internal,
        2: info_internal,
        3: info_internal,
        4: info_internal,
        5: info_internal,
        6: info_internal,
        7: info_internal,
        8: info_internal
    }

    # If we want use the grayscale image, use this
    # img = Image.open(Path(args.img)).convert('L')
    img = np.array(img)
    nx, ny = img.shape[1], img.shape[0]

    print("Interpolate image...")
    x_interp = np.arange(nx)
    y_interp = np.arange(ny)
    z_interp = np.arange(1)

    # We need to flix x-coords and transpose because on how img is stored in the PIL module
    interp = RGI((x_interp, y_interp), np.transpose(np.array(img)[::-1, :, 0]), method="cubic")

    print("Create mesh...")
    geometry_utilities_config = gedim.GeometryUtilitiesConfig()
    geometry_utilities_config.tolerance1_d = tolerance1_d
    geometry_utilities_config.tolerance2_d = tolerance2_d
    geometry_utilities = gedim.GeometryUtilities(geometry_utilities_config)
    mesh_utilities = gedim.MeshUtilities()

    refinement_utilities = gedim.RefinementUtilities(geometry_utilities, mesh_utilities)

    mesh_data = gedim.MeshMatrices()
    mesh = gedim.MeshMatricesDAO(mesh_data)
    mesh_type = polydim.pde_tools.mesh.pde_mesh_utilities.MeshGenerator_Types_2D(0)

    polydim.pde_tools.mesh.pde_mesh_utilities.create_mesh_2_d(geometry_utilities,
                                                              mesh_utilities,
                                                              mesh_type,
                                                              pde_domain,
                                                              mesh_max_relative_area,
                                                              mesh)

    mesh_utilities.compute_cell1_d_cell2_d_neighbours(mesh)

    cell1d_s_quality_weight: float = 0.5
    cell1d_s_aligned_weight: float = 1.0
    theta: float = refinement_theta
    tolerance: float = refinement_tolerance

    refinement = int(0)
    estimator_eta: float = 1.0
    solution_norm_l2: float = 1.0

    method_order = int(1)
    quadrature_order = int(3)

    print("Create Discrete Local Space...")
    method_type = polydim.pde_tools.local_space_pcc_2_d.MethodTypes(1)
    reference_element_data = polydim.pde_tools.local_space_pcc_2_d.create_reference_element(method_type, method_order)

    quadrature = polydim.vem.quadrature.VEM_Quadrature_2D()
    quadrature_data = quadrature.compute_pcc_2_d(quadrature_order)

    while refinement < refinement_max_iterations and estimator_eta >= tolerance * solution_norm_l2:

        # Mesh file path
        export_mesh_path = export_path + "/Mesh" + str(refinement)
        if not os.path.exists(export_mesh_path):
            os.makedirs(export_mesh_path)

        if export_refinement_to_vtu:
            vtk_utilities = ExportVTKUtilities()
            vtk_utilities.export_mesh(export_mesh_path, mesh)

        print("Compute Geometric Properties...")
        ref_mesh_geometric_data = refinement_utilities.refine_polygon_cell_initialize_geometric_data(mesh)
        mesh_geometric_data = refinement_utilities.convert_refinement_geometric_data_to_mesh_geometric_data(ref_mesh_geometric_data, mesh)

        num_cell0_ds = mesh.cell0_d_total_number()

        # Initialize Discrete Space
        mesh_connectivity_data = polydim.pde_tools.mesh.MeshMatricesDAO_mesh_connectivity_data(mesh)

        dof_manager = polydim.pde_tools.do_fs.DOFsManager()
        mesh_do_fs_info = polydim.pde_tools.local_space_pcc_2_d.set_mesh_do_fs_info(reference_element_data, mesh,
                                                                                    boundary_info)
        do_fs_data = dof_manager.create_do_fs_2_d(mesh_do_fs_info, mesh_connectivity_data)
        assembler_utilities_obj = assembler_utilities()
        count_do_fs_data = assembler_utilities_obj.count_do_fs([do_fs_data])
        do_fs_data_indices = dof_manager.compute_cells_do_fs_indices(do_fs_data, 2)

        evaluation_points = mesh.cell0_ds_coordinates()

        for c in range(mesh.cell2_d_total_number()):

            if not mesh.cell2_d_is_active(c):
                continue

            internal_quadrature = quadrature.polygon_internal_quadrature(quadrature_data.reference_triangle_quadrature,
                                                                         mesh_geometric_data.cell2_ds_triangulations[c])

            evaluation_points = np.concatenate((evaluation_points, internal_quadrature.points), axis=1)

        evals = image_values(evaluation_points[0, :].T, evaluation_points[1, :].T, interp)

        cell0_ds_numeric = np.zeros(num_cell0_ds)
        num_eval_points = len(evals)
        cell0_ds_exact = np.zeros(num_eval_points - num_cell0_ds)

        for i in range(num_eval_points):

            if i < num_cell0_ds:
                cell0_ds_numeric[i] = evals[i]
            else:
                cell0_ds_exact[i - num_cell0_ds] = evals[i]

        error_l2, norm_l2, mesh_size, cell2_ds_error_l2 = post_process_solution(geometry_utilities_config,
                                                                                mesh,
                                                                                mesh_geometric_data,
                                                                                do_fs_data,
                                                                                do_fs_data_indices,
                                                                                count_do_fs_data,
                                                                                reference_element_data,
                                                                                quadrature_data,
                                                                                cell0_ds_numeric,
                                                                                cell0_ds_exact)

        estimator_eta = error_l2
        solution_norm_l2 = norm_l2

        cell2d_s_to_refine_index = cell2_ds_to_refine_index_estimator(mesh, cell2_ds_error_l2, theta)

        print("{:<10} {:<10} {:<10} {:<10}"
              .format('Cell2Ds', 'DOFs', 'h', 'residual'))

        print("{:<10d} {:<10d} {:<10.2e} {:<10.2e}".format(mesh.cell2_d_total_number(),
                                                           count_do_fs_data.num_total_do_fs,
                                                           mesh_size, error_l2 / norm_l2))



        if use_hanging_nodes:
            refinement_utilities.refine_mesh2_d(cell2d_s_to_refine_index.tolist(),
                                                cell1d_s_quality_weight,
                                                cell1d_s_aligned_weight,
                                                ref_mesh_geometric_data,
                                                mesh)
        else:
            refinement_utilities.refine_mesh_2_d_triangles(geometry_utilities, cell2d_s_to_refine_index.tolist(), ref_mesh_geometric_data, mesh)

        extraction_data = gedim.MeshUtilities.ExtractActiveMeshData()
        mesh_utilities.extract_active_mesh(mesh, extraction_data)

        refinement += 1

        print("Refinement {} / {} Estimator {:<.3e} / {:<.3e}".format(refinement, refinement_max_iterations,
                                                                      estimator_eta / solution_norm_l2, tolerance))

    evaluation_points = mesh.cell0_ds_coordinates()
    solution_values = image_values(evaluation_points[0, :].T, evaluation_points[1, :].T, interp)

    return mesh, evaluation_points, solution_values
