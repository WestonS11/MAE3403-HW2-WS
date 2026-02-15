# region imports
from copy import deepcopy
from NumericalMethods import GaussSeidel
from Gauss_Elim import AugmentMatrix
# endregion

def main():
    #Defining system of equations
    Aaug1 = [[3, 1, -1, 2],
             [1, 4, 1, 12],
             [2, 1, 2, 10]]
    x1 = [0, 0, 0]  # Initial guess vector

    sol1 = GaussSeidel(Aaug1, x1)
    # Formatting the output for readability
    print("Solution for System 1:", [round(v, 4) for v in sol1])

    # System 2 from PDF (4x4)
    Aaug2 = [[1, -10, 2, 4, 2],
             [3, 1, 4, 12, 12],
             [9, 2, 3, 4, 21],
             [-1, 2, 7, 3, 37]]
    x2 = [0, 0, 0, 0]

    sol2 = GaussSeidel(Aaug2, x2)
    print("Solution for System 2:", [round(v, 4) for v in sol2])


if __name__ == "__main__":
    main()