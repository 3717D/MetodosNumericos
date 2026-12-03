import sympy as sp
import numpy as np
# ------ SECCION 2: LAPLACE -------
import sympy as sp
import numpy as np
# ------ SECCION 2: LAPLACE -------

s = sp.Symbol("s")

def Vs(expr_s):
    return 12 / (s*(sp.exp(-expr_s) + 1))

As = np.array([
    [(5/4)*s + 6 + (3/s), -2, -(1/4)*s - 1 - (1/s), 0],
    [-2, 2*s + (15/2) + (6/s), 0, -(1/2)*s - (3/2) - (2/s)],
    [-(1/4)*s - 1 - (1/s), 0, (3/2)*s + (13/2) + (7/2)*(1/s), -3],
    [0, -(1/2)*s - (3/2) - (2/s), -3, s + (19/2) + (16/(3*s))],
], dtype=object)

bs = np.array([Vs(s), 0, 0, 0], dtype=object)

def gaussiana(A, b):
    f = A.shape[0]
    print("[A|b] = \n",np.column_stack((A, b)))
    for k in range(f-1):
        if A[k,k] == 0:
            print("\t ------")
            print("Pivote igual a 0\n")
            
        for j in range(k+1, f):
            if A[j,k] != 0:
                A[[k, j]] = A[[j, k]]
                b[[k, j]] = b[[j, k]]
                print("\t ------")
                print("\n R_",k + 1,"-> <- R_",j + 1," \n")
                print("\n", np.column_stack((A, b)))
                # Abajo, para detener cuando sea diferente de 0
                break
            
            else:
                print("Det(A) =",np.linalg.det(A))
                raise ValueError("El sistema no tiene solución única.")

    for i in range(k + 1 ,f):
        # Determinacion del factor por el que hay que multiplicar
        factor = -A[i,k]/A[k,k]
        # operacion en A y b
        A[i, k:] =   factor*A[k,k:] + A[i,k:]
        b[i] = factor*b[k] + b[i]
        # separacion 
        print("--------------------------------------------------")
        print("\n R_",i + 1,"->", factor,"*R_",i," + R_",i + 1,"\n")
        print("\n",  np.column_stack((A, b)))

    # vector de ceros del mismo tamaño del numero de filas
    x = np.zeros(f)

    for i in range(f - 1, -1, -1):

        S = 0

        for j in range(i + 1, f):

            S = S + A[i,j]*x[j]

        x[i] = (b[i] - S)/A[i,i]

        print(x)

    return x

x = gaussiana(As, bs)
# No logré hacer que funcionara la gaussiana, y sin esta no puedo continuar

x2 = sp.Matrix(As).LUsolve(sp.Matrix(bs))
print(x2)
# Y esta ni siquiera puedo simplificarla


# ------- SECCION 3: EULER ----------

# QUE SE SUPONE QUE SEA UN VECTOR DE ESTADOOOOOOO

# ------- SECCION 4: FOURIER --------

T = 2
w0 = np.pi
c0 = 12
a0 = 12

def vs(t):
    if t%2 != 0:
        return 12
        # Cuando t pasa de 0 a 1, el voltaje es 12
        # Cuando t pasa de 1 a 2, el voltaje es 0
    else: return 0

# Ya no pude agregar nada más. Bloqueo. El script que me dió la imagen adjunta en el documento es el siguiente:
"""
t = np.linspace(0, 30, 60001)

# Fuente: 12 V en [2k, 2k+1), 0 V en [2k+1, 2k+2)
vs = np.where(np.mod(t, 2) < 1, 12.0, 0.0)

# Serie compleja: c0 + sum_{n impar, 1..19} [ c_n e^{j n pi t} + conj(c_n) e^{-j n pi t} ]
# con c0 = 6 y c_n = 12/(j n pi)
n = np.arange(1, 20, 2)[:, None]
cn = 12 / (1j * n * np.pi)
v10 = 6 + (cn * np.exp(1j * n * np.pi * t) + np.conj(cn) * np.exp(-1j * n * np.pi * t)).sum(axis=0).real

plt.figure(figsize=(11, 4))
plt.plot(t, vs, "k", lw=1.6, label=r"$v_s(t)$ (fuente)")
plt.plot(t, v10, "r", lw=0.9, label=r"$v_{10}(t)$ (serie compleja, $c_0$ + 10 armónicos y conjugados)")
plt.title("G1(a). Fuente y reconstrucción por serie compleja de Fourier, 0 ≤ t ≤ 30 s")
plt.xlabel("t (s)")
plt.ylabel("Voltaje (V)")
plt.xlim(0, 30)
plt.legend(loc="upper right")
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig("G1a.png", dpi=200)
plt.show()
"""

