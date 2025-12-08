import argparse
from pics2mesh import pics2mesh


def main():
    # Reading path file argument from command line
    parser = argparse.ArgumentParser()
    parser.add_argument('--img', dest='img', type=str, default="./original.jpg", help='Path of the file containing the image')
    parser.add_argument('-tol1', '--tolerance-1-d', dest='tolerance1_d', default=1.0e-08, type=float, help="Geometric Tolerance 1D")
    parser.add_argument('-tol2', '--tolerance-2-d', dest='tolerance2_d', default=1.0e-14, type=float, help="Geometric Tolerance 2D")
    parser.add_argument('-area', '--mesh-max-relative-area', dest='max_relative_area', default=0.01, type=float, help="Mesh max relative area")
    parser.add_argument('-rmi', '--refinement-max-iter', dest='refinement_max_iter', default=30, type=int, help="refinement max number of iterations")
    parser.add_argument('-uhn', '--use-hanging-nodes', dest='use_hanging_nodes', default=False, type=bool, help="use hanging nodes")
    parser.add_argument('-theta', '--ref-theta', dest='ref_theta', default=0.5, type=float, help="ref theta")
    parser.add_argument('-reftol', '--ref-tol', dest='ref_tol', default=1.0e-02, type=float, help="ref tolerance")
    parser.add_argument('-export', '--export-path', dest='export_path', default='./Export', type=str, help="Export Path")
    args = parser.parse_args()

    pics2mesh(args.img, args.tolerance1_d, args.tolerance2_d, args.max_relative_area,
              args.refinement_max_iter, args.use_hanging_nodes,
              args.ref_theta, args.ref_tol, args.export_path)

if __name__ == "__main__":
    main()
