# Bioinformática — Análisis Estructural de Proteínas PDB (`1B8Q`)

Práctica de laboratorio de **Bioinformática 2** enfocada en el procesamiento de archivos del **Protein Data Bank (PDB)** en Python para calcular el **centroide geométrico** y el **centro de masa (COM)** de la proteína `1B8Q`.

## Descripción

Este notebook descarga la estructura tridimensional `1B8Q.pdb` directamente desde el repositorio de [RCSB PDB](https://www.rcsb.org/structure/1B8Q), extrae las coordenadas atómicas (`X`, `Y`, `Z`) y los símbolos de elementos químicos a partir de los registros `ATOM` según el formato de columnas fijas PDB, y realiza cuatro cálculos comparativos:

1. **Centroide** considerando todos los átomos.
2. **Centroide** excluyendo átomos de hidrógeno (`H`).
3. **Centro de masa (COM)** considerando todos los átomos.
4. **Centro de masa (COM)** excluyendo átomos de hidrógeno (`H`).

## Fundamento Matemático

- **Centroide geométrico:** promedio aritmético de las coordenadas cartesianas de los $N$ átomos seleccionados.

  $$\vec{C} = \frac{1}{N}\sum_{i=1}^{N}\vec{r}_i$$

- **Centro de masa (COM):** promedio ponderado por la masa atómica $m_i$ (en g/mol) de cada elemento (`H`, `C`, `N`, `O`, `S`, `P`).

  $$\vec{R}_{\text{COM}} = \frac{\sum_{i=1}^{N} m_i \vec{r}_i}{\sum_{i=1}^{N} m_i}$$

## Contenido del Repositorio

- `Bioinformatica2_Laboratorio_sesion__EnriqueRamirezVerde.ipynb`: Notebook principal con la descarga de datos, exploración del formato PDB y cálculo de centroides y centros de masa.

## Requisitos

- Python 3.8+
- Jupyter Notebook o Google Colab
- Librerías de Python:
  - `numpy`
  - `periodictable`
- Herramienta `wget` (o descarga manual de `1B8Q.pdb` desde RCSB PDB si se ejecuta localmente en Windows)

Instalación de dependencias:

```bash
pip install numpy periodictable
```

## Cómo ejecutarlo

### Opción 1: Google Colab (recomendado)
1. Sube el archivo `.ipynb` a [Google Colab](https://colab.research.google.com/).
2. Ejecuta las celdas en orden secuencial (`Entorno de ejecución > Ejecutar todas`).

### Opción 2: Entorno local
1. Clona el repositorio:
   ```bash
   git clone https://github.com/EnriqueVerde/Bioinformatica.git
   cd Bioinformatica
   ```
2. Instala las dependencias:
   ```bash
   pip install numpy periodictable jupyter
   ```
3. Descarga el archivo `1B8Q.pdb` en la misma carpeta (si no cuentas con `wget`):
   ```bash
   curl -O https://files.rcsb.org/download/1B8Q.pdb
   ```
4. Abre el notebook:
   ```bash
   jupyter notebook Bioinformatica2_Laboratorio_sesion__EnriqueRamirezVerde.ipynb
   ```

## Resultados Obtenidos (`1B8Q.pdb`)

| Métrica | Átomos considerados | X (Å) | Y (Å) | Z (Å) |
| :--- | :---: | :---: | :---: | :---: |
| Centroide (todos los átomos) | 31,035 | 0.031 | 0.014 | 0.008 |
| Centroide (sin hidrógenos) | 15,090 | 0.036 | 0.004 | 0.026 |
| Centro de Masa (todos los átomos) | 31,035 | 0.0337 | 0.0030 | 0.0248 |
| Centro de Masa (sin hidrógenos) | 15,090 | 0.0343 | 0.0014 | 0.0276 |

> **Nota:** El archivo `1B8Q.pdb` contiene múltiples modelos estructurales, por lo que los `31,035` registros `ATOM` (`15,090` átomos pesados y `15,945` hidrógenos) corresponden al conjunto completo de registros `ATOM` del archivo.

## Autor

- **Enrique Ramírez Verde** — Laboratorio de Bioinformática 2
