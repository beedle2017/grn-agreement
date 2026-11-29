import numpy as np
from eval import frobenius

A_test = np.array([[0, 3, 4], [3, 4, 0]])
B_test = np.array([[1, 1, 1], [0, 0, 0]])

print(frobenius(A_test, B_test))