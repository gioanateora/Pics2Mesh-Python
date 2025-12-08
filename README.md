# 📸 Pics2Mesh

**pics2mesh** is a Python package that reconstructs an image using a **mesh** refined through the **Finite Element Method (FEM)** or **Virtual Element Method (VEM)**. The goal is to approximate the original picture with increasing accuracy by performing multiple refinement steps.

---

## 🧠 How It Works
Pics2Mesh is built on top of [**pypolydim**](https://pypi.org/project/pypolydim/), which provides the underlying mesh representation and FEM refinement operations. Thus, to use this package, please cite the **PolyDiM** reference as indicated in the pypolydim documentation.

Here is a high‑level overview of the pipeline:
1. **Input**: Start with an image.
2. **Initial Mesh**: A coarse mesh is generated over the image domain.
3. **Refinement**: The mesh is iteratively refined to better capture gradients and structures.
4. **Reconstruction**: The refined mesh is used to reconstruct an approximation of the original image.

---

## 📷 Example Workflow
Below is an example layout you can copy into your GitHub README to display the original image, five refinement steps, and the final reconstruction. The arrows help show the progression:

```
![original](images/original.jpg)
      ⬇️
![ref1](images/refinement_1.jpg)
      ⬇️
![ref2](images/refinement_2.jpg)
      ⬇️
![ref3](images/refinement_3.jpg)
      ⬇️
![ref4](images/refinement_4.jpg)
      ⬇️
![ref5](images/refinement_5.jpg)
      ⬇️
✨ **Final Reconstruction** ✨
![final](images/reconstructed.jpg)
```


---

## 📦 Installation
```bash
pip install pics2mesh
```

---

## 📝 Quick Usage
```python
def main():
    # Reading path file argument from command line
    parser = argparse.ArgumentParser()
    parser.add_argument('--img', dest='img', type=str, default="./pupazzo.jpg", help='Path of the file containing the image')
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
```

If **use_hanging_nodes** is set to **true**, refinement strategies will be performed using VEM and hanging nodes are allowed. Otherwise, it produces a pure triangular mesh by adopting standard FEM refinement strategies.


---



