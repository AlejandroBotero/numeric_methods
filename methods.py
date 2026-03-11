import math
from typing import Callable, List, Optional


def es_dominante(A: List[List[float]]) -> bool:
    """
    Verifica si una matriz A es estrictamente dominante por diagonales.
    Una matriz es dominante si el valor absoluto del elemento en la diagonal
    es mayor que la suma de los valores absolutos de los demás elementos de la fila.
    """
    n = len(A)
    for i in range(n):
        diagonal = abs(A[i][i])
        suma_fila = sum(abs(A[i][j]) for j in range(n) if i != j)
        if diagonal <= suma_fila:
            return False
    return True


def gauss_seidel(
    A: List[List[float]],
    b: List[float],
    x0: Optional[List[float]] = None,
    tol: float = 1e-10,
    max_iter: int = 1000,
) -> List[float]:
    """
    Resuelve el sistema lineal Ax = b utilizando el método de Gauss-Seidel.

    Args:
        A: Matriz de coeficientes (cuadrada).
        b: Vector de términos independientes.
        x0: Estimación inicial (si es None, se usa un vector de ceros).
        tol: Tolerancia para la convergencia.
        max_iter: Número máximo de iteraciones.

    Returns:
        Vector solución aproximado x.
    """
    n = len(A)
    x = list(x0) if x0 is not None else [0.0] * n

    for _ in range(max_iter):
        x_anterior = x[:]

        for i in range(n):
            # Suma de A[i][j] * x[j] para j != i
            # Usamos los valores ya actualizados de x para los índices menores a i
            suma = sum(A[i][j] * x[j] for j in range(n) if j != i)
            x[i] = (b[i] - suma) / A[i][i]

        # Comprobar convergencia usando la norma euclidiana
        distancia = math.sqrt(sum((x[i] - x_anterior[i]) ** 2 for i in range(n)))
        if distancia < tol:
            break

    return x


def derivada_progresiva_dos_puntos(
    f: Callable[[float], float], x: float, h: float = 1e-7
) -> float:
    """
    Aproxima la derivada de f en x usando diferencia finita hacia adelante (2 puntos).
    f'(x) ≈ (f(x + h) - f(x)) / h
    """
    return (f(x + h) - f(x)) / h


def derivada_regresiva_dos_puntos(
    f: Callable[[float], float], x: float, h: float = 1e-7
) -> float:
    """
    Aproxima la derivada de f en x usando diferencia finita hacia atrás (2 puntos).
    f'(x) ≈ (f(x) - f(x - h)) / h
    """
    return (f(x) - f(x - h)) / h


def derivada_central_dos_puntos(
    f: Callable[[float], float], x: float, h: float = 1e-7
) -> float:
    """
    Aproxima la derivada de f en x usando diferencia finita central (2 puntos).
    f'(x) ≈ (f(x + h) - f(x - h)) / (2 * h)
    """
    return (f(x + h) - f(x - h)) / (2 * h)


def derivada_progresiva_tres_puntos(
    f: Callable[[float], float], x: float, h: float = 1e-7
) -> float:
    """
    Aproxima la derivada de f en x usando diferencia finita hacia adelante de 3 puntos.
    f'(x) ≈ (-3f(x) + 4f(x+h) - f(x+2h)) / (2h)
    """
    return (-3 * f(x) + 4 * f(x + h) - f(x + 2 * h)) / (2 * h)


def raiz_richardson(
    f: Callable[[float], float], p0: float, h: float = 0.01, max_iter: int = 10
) -> float:
    """
    Usa la extrapolación de Richardson para mejorar la estimación de la derivada
    dentro de un proceso similar al método de Newton para encontrar raíces.
    """
    p = p0
    for _ in range(max_iter):
        fp = f(p)
        if abs(fp) < 1e-12:
            return p

        # Derivadas con paso h y h/2
        d1 = (f(p + h) - fp) / h
        d2 = (f(p + h / 2) - fp) / (h / 2)

        # Extrapolación de Richardson (orden superior)
        derivada_mejorada = 2 * d2 - d1

        if abs(derivada_mejorada) < 1e-15:
            break

        p = p - fp / derivada_mejorada
    return p


def metodo_newton(
    f: Callable[[float], float], p0: float, max_iter: int = 100, tol: float = 1e-7
) -> float:
    """
    Encuentra una raíz de f(x) = 0 usando el método de Newton-Raphson.
    La derivada se aproxima numéricamente.
    """
    p = p0
    for _ in range(max_iter):
        df = derivada_central_dos_puntos(f, p)
        if abs(df) < 1e-15:
            break

        p_nuevo = p - f(p) / df
        if abs(p_nuevo - p) < tol:
            return p_nuevo
        p = p_nuevo

    return p


def metodo_secante(
    f: Callable[[float], float],
    p0: float,
    p1: float,
    max_iter: int = 100,
    tol: float = 1e-7,
) -> float:
    """
    Encuentra una raíz de f(x) = 0 usando el método de la secante.
    """
    for _ in range(max_iter):
        f_p0 = f(p0)
        f_p1 = f(p1)

        if abs(f_p1 - f_p0) < 1e-15:
            break

        p2 = p1 - f_p1 * (p1 - p0) / (f_p1 - f_p0)

        if abs(p2 - p1) < tol:
            return p2

        p0, p1 = p1, p2

    return p1


def diferencias_divididas(x: List[float], y: List[float]) -> List[List[float]]:
    """
    Calcula la tabla de diferencias divididas de Newton para interpolación.
    """
    n = len(x)
    tabla = [[0.0] * n for _ in range(n)]

    for i in range(n):
        tabla[i][0] = y[i]

    for j in range(1, n):
        for i in range(n - j):
            tabla[i][j] = (tabla[i + 1][j - 1] - tabla[i][j - 1]) / (x[i + j] - x[i])

    return tabla


def polinomio_taylor_aprox(
    f: Callable[[float], float], x0: float, h: float, orden: int = 2
) -> float:
    """
    Aproxima f(x0 + h) usando un polinomio de Taylor de cierto orden.
    Las derivadas se calculan numéricamente de forma simplificada.
    """
    resultado = f(x0)

    if orden >= 1:
        df = derivada_central_dos_puntos(f, x0)
        resultado += df * h

    if orden >= 2:
        # Aproximación de la segunda derivada: f''(x) ≈ (f(x+h) - 2f(x) + f(x-h)) / h^2
        step = 1e-4
        d2f = (f(x0 + step) - 2 * f(x0) + f(x0 - step)) / (step**2)
        resultado += (d2f * (h**2)) / 2

    return resultado


print(
    diferencias_divididas([1, 1.3, 1.6, 1.9, 2.2], [0.7651, 0.62, 0.4554, 0.2818, 0.0])
)
