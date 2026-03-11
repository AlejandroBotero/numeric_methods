# Métodos Numéricos

Este repositorio contiene implementaciones en Python de diversos métodos numéricos fundamentales para el álgebra lineal, cálculo de derivadas, búsqueda de raíces e interpolación.

## Índice

1. [Sistemas de Ecuaciones Lineales](#sistemas-de-ecuaciones-lineales)
   - [Matriz Dominante](#matriz-dominante)
   - [Método de Gauss-Seidel](#método-de-gauss-seidel)
2. [Diferenciación Numérica](#diferenciación-numérica)
   - [Diferencias de Dos Puntos](#diferencias-de-dos-puntos)
   - [Diferencias de Tres Puntos](#diferencias-de-tres-puntos)
3. [Búsqueda de Raíces](#búsqueda-de-raíces)
   - [Método de Newton-Raphson](#método-de-newton-raphson)
   - [Método de la Secante](#método-de-la-secante)
   - [Extrapolación de Richardson](#extrapolación-de-richardson)
4. [Interpolación y Aproximación](#interpolación-y-aproximación)
   - [Diferencias Divididas de Newton](#diferencias-divididas-de-newton)
   - [Polinomio de Taylor](#polinomio-de-taylor)

---

## Sistemas de Ecuaciones Lineales

### Matriz Dominante

Una matriz $A$ de $n  imes n$ es **estrictamente dominante por diagonales** si para cada fila, el valor absoluto del elemento de la diagonal es mayor que la suma de los valores absolutos de los demás elementos de esa fila:

$$|a_{ii}| > \sum_{j
eq i} |a_{ij}|$$

Esta propiedad es una condición suficiente (aunque no necesaria) para garantizar la convergencia de métodos iterativos como Gauss-Seidel.

### Método de Gauss-Seidel
Es un método iterativo para resolver sistemas $Ax = b$. A diferencia del método de Jacobi, Gauss-Seidel utiliza los valores recién calculados de $x$ tan pronto como están disponibles.

La fórmula de actualización para el componente $i$ en la iteración $k+1$ es:

$$x_i^{(k+1)} = \frac{1}{a_{ii}} \left( b_i - \sum_{j < i} a_{ij} x_j^{(k+1)} - \sum_{j > i} a_{ij} x_j^{(k)} \right)$$

## Diferenciación Numérica

Se aproximan las derivadas utilizando la definición de límite con un paso $h$ pequeño.

### Diferencias de Dos Puntos
1. **Progresiva:** $f'(x) \approx \frac{f(x+h) - f(x)}{h}$
2. **Regresiva:** $f'(x) \approx \frac{f(x) - f(x-h)}{h}$
3. **Central:** $f'(x) \approx \frac{f(x+h) - f(x-h)}{2h}$ (Más precisa, error de orden $O(h^2)$).

### Diferencias de Tres Puntos
Utiliza un punto adicional para mejorar la precisión. Para la diferencia progresiva de tres puntos:

$$f'(x) \approx \frac{-3f(x) + 4f(x+h) - f(x+2h)}{2h}$$

---

## Búsqueda de Raíces

### Método de Newton-Raphson
Utiliza la recta tangente a la función para aproximar la raíz. Dado un punto inicial $p_0$, la iteración es:

$$p_{n+1} = p_n - \frac{f(p_n)}{f'(p_n)}$$

Requiere que la derivada no sea cero cerca de la raíz.

### Método de la Secante
Similar a Newton, pero evita el cálculo de la derivada sustituyéndola por la pendiente de la secante que pasa por dos puntos previos:

$$p_{n+1} = p_n - f(p_n) \frac{p_n - p_{n-1}}{f(p_n) - f(p_{n-1})}$$

### Extrapolación de Richardson
Se utiliza para generar aproximaciones de mayor orden a partir de aproximaciones de menor orden. En la función `raiz_richardson`, se aplica para mejorar la estimación de la derivada dentro de un proceso iterativo, combinando resultados con pasos $h$ y $h/2$.

---

## Interpolación y Aproximación

### Diferencias Divididas de Newton
Se utilizan para encontrar los coeficientes del polinomio interpolador de Newton. La diferencia dividida de orden $k$ se define recursivamente:

$$f[x_i, x_{i+1}, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}$$

El polinomio resultante tiene la forma:
$$P_n(x) = f[x_0] + f[x_0, x_1](x-x_0) + \dots + f[x_0, \dots, x_n](x-x_0)\dots(x-x_{n-1})$$

### Polinomio de Taylor
Aproxima una función $f(x)$ cerca de un punto $x_0$ mediante una suma finita de sus derivadas:

$$f(x_0 + h) \approx \sum_{n=0}^{N} \frac{f^{(n)}(x_0)}{n!} h^n$$

En la implementación, se calcula hasta el segundo orden ($N=2$) utilizando aproximaciones numéricas para las derivadas.
