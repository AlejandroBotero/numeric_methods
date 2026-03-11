import math
from methods import (
    es_dominante, gauss_seidel, 
    derivada_progresiva_dos_puntos, 
    metodo_newton, metodo_secante,
    diferencias_divididas
)

def test_gauss_seidel():
    print("Probando Gauss-Seidel...")
    # Sistema:
    # 10x - y + 2z = 6
    # -x + 11y - z = 25
    # 2x - y + 10z = -11
    A = [[10, -1, 2], [-1, 11, -1], [2, -1, 10]]
    b = [6, 25, -11]
    x = gauss_seidel(A, b)
    print(f"Solución obtenida: {x}")
    
    # Verificación: Ax ≈ b
    for i in range(len(A)):
        suma = sum(A[i][j] * x[j] for j in range(len(x)))
        assert math.isclose(suma, b[i], rel_tol=1e-5)
    print("Gauss-Seidel: OK")

def test_derivada():
    print("Probando derivada...")
    f = lambda x: x**2
    d = derivada_progresiva_dos_puntos(f, 2)
    print(f"Derivada de x^2 en 2 (aprox): {d}")
    assert math.isclose(d, 4, rel_tol=1e-5)
    print("Derivada: OK")

def test_newton():
    print("Probando Newton...")
    f = lambda x: x**2 - 2
    root = metodo_newton(f, 1.5)
    print(f"Raíz de x^2 - 2 (Newton): {root}")
    assert math.isclose(root, math.sqrt(2), rel_tol=1e-5)
    print("Newton: OK")

def test_secante():
    print("Probando Secante...")
    f = lambda x: x**2 - 2
    root = metodo_secante(f, 1, 2)
    print(f"Raíz de x^2 - 2 (Secante): {root}")
    assert math.isclose(root, math.sqrt(2), rel_tol=1e-5)
    print("Secante: OK")

if __name__ == "__main__":
    try:
        test_gauss_seidel()
        test_derivada()
        test_newton()
        test_secante()
        print("\n¡Todas las pruebas pasaron exitosamente!")
    except Exception as e:
        import traceback
        traceback.print_exc()
        print(f"\nError en las pruebas: {e}")
