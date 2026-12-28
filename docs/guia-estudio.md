# Guía de revisión

1. **Cinética:** identificar X, Y, Z, autocatalisis e inhibición. Derivar las tres ecuaciones. ¿Por qué A y B se mantienen constantes?
2. **Adimensionalización:** derivar u, v, w, epsilon, epsilon' y q. Sustituir a mano los valores originales y comprobar la separación de escalas.
3. **Reducción:** imponer la relación estacionaria de w, comprobar sus hipótesis y estudiar el error con el modelo completo.
4. **Patrones:** derivar las ecuaciones cúbicas, reconocer que describen otro modelo. Calcular ambos puntos fijos y jacobianos.
5. **Estabilidad:** diagonalizar J y J-Dk². Explicar por qué difusión idéntica no puede producir una inestabilidad de Turing a partir de un equilibrio estable.
6. **Métodos numéricos:** derivar el stencil de cinco puntos, explicar no flujo, deducir CFL, revisar solver.py línea por línea.
7. **Validación:** interpretar tasas de crecimiento, refinamiento espacial y temporal, semilla y diferencias con el código histórico. Ejecutar las 12 pruebas.
8. **Fenomenología:** comparar perfiles estacionarios, oscilaciones y excitación finita, separando casos históricos y nuevos.
9. **Publicación:** revisar autoría, licencia, referencias y límites. No cambiar la visibilidad sin autorización.

## Preguntas de defensa

- ¿Qué significa un autovalor con parte real positiva en un sistema homogéneo y en un modo espacial?
- ¿Por qué un método estable para difusión puede fallar por cinética rápida?
- ¿Qué mide la desviación estándar espacial y qué no mide?
- ¿Cómo distinguir una onda viajera de un patrón estacionario?
- ¿Cómo estimar la velocidad de onda a mayor resolución temporal?
- ¿Qué validación experimental necesitaríamos para conectar el modelo con concentraciones reales?
