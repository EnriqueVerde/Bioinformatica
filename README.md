# Bioinformática — Prácticas de Laboratorio

Repositorio con prácticas y notebooks de laboratorio de **Bioinformática** en Python y GROMACS (Google Colab / Jupyter Notebook), abarcando análisis estructural de proteínas en formato PDB, simulación de dinámica molecular 2D y simulaciones completas de dinámica molecular con GROMACS.

## Índice de Prácticas

| # | Práctica | Notebook | Temas principales |
| :-: | :--- | :--- | :--- |
| 1 | Análisis Estructural de `1B8Q` | [`Bioinformatica2_Laboratorio_sesion__EnriqueRamirezVerde.ipynb`](./Bioinformatica2_Laboratorio_sesion__EnriqueRamirezVerde.ipynb) | Lectura de archivos PDB, centroide geométrico y centro de masa (COM) con y sin hidrógenos |
| 2 | Simulación 2D de Dinámica Molecular (Lab 4) | [`Laboratorio_4_ERV_6AV1.ipynb`](./Laboratorio_4_ERV_6AV1.ipynb) | Dinámica molecular 2D de $\text{H}_2\text{O}$, $\text{CO}$ y $\text{O}_2$, Ley de Hooke, Coulomb y animación con OpenCV |
| 3 | Simulación de Dinámica Molecular con GROMACS (Lab 5) | [`Lab_Session_5_Molecular_Dynamics_Simulations.ipynb`](./Lab_Session_5_Molecular_Dynamics_Simulations.ipynb) | Pipeline completo en GROMACS (solvatación, iones, EM, NVT, NPT, MD 0.25 ns) y análisis RMSD, Rg, SASA y RMSF |
| 4 | Generación de Secuencias Proteicas Aleatorias y Biopython (Lab 6) | [`LAboratorio_6_Bio_ERV.ipynb`](./LAboratorio_6_Bio_ERV.ipynb) | Generación aleatoria de secuencias de aminoácidos (200 aa) y configuración de `Biopython` (`NCBIWWW` / `NCBIXML`) para BLAST |
| 5 | Ángulos Diedros ($\phi, \psi$) y Carbonos Alfa con `Bio.PDB` (Lab 8) | [`Laboratorio_8_ERV.ipynb`](./Laboratorio_8_ERV.ipynb) | Parseo de estructuras PDB con Biopython (`PPBuilder`), ángulos torsionales $(\phi, \psi)$ y coordenadas de átomos `CA` |

---

## 1. Análisis Estructural de Proteínas PDB (`1B8Q`)

Notebook: [`Bioinformatica2_Laboratorio_sesion__EnriqueRamirezVerde.ipynb`](./Bioinformatica2_Laboratorio_sesion__EnriqueRamirezVerde.ipynb)

### Descripción
Descarga la estructura tridimensional `1B8Q.pdb` directamente desde [RCSB PDB](https://www.rcsb.org/structure/1B8Q), extrae coordenadas atómicas (`X`, `Y`, `Z`) y símbolos químicos desde los registros `ATOM` del formato PDB de columnas fijas, y calcula:

1. **Centroide geométrico** (todos los átomos y excluyendo hidrógenos):
   $$\vec{C} = \frac{1}{N}\sum_{i=1}^{N}\vec{r}_i$$

2. **Centro de masa — COM** (todos los átomos y excluyendo hidrógenos), ponderado por masa atómica $m_i$ (`H`, `C`, `N`, `O`, `S`, `P`):
   $$\vec{R}_{\text{COM}} = \frac{\sum_{i=1}^{N} m_i \vec{r}_i}{\sum_{i=1}^{N} m_i}$$

### Resultados obtenidos (`1B8Q.pdb`)

| Métrica | Átomos considerados | X (Å) | Y (Å) | Z (Å) |
| :--- | :---: | :---: | :---: | :---: |
| Centroide (todos los átomos) | 31,035 | 0.031 | 0.014 | 0.008 |
| Centroide (sin hidrógenos) | 15,090 | 0.036 | 0.004 | 0.026 |
| Centro de Masa (todos los átomos) | 31,035 | 0.0337 | 0.0030 | 0.0248 |
| Centro de Masa (sin hidrógenos) | 15,090 | 0.0343 | 0.0014 | 0.0276 |

> **Nota:** `1B8Q.pdb` contiene múltiples modelos estructurales, por lo que los `31,035` registros `ATOM` (`15,090` átomos pesados y `15,945` hidrógenos) corresponden al total de registros `ATOM` del archivo.

---

## 2. Simulación 2D de Dinámica Molecular — Laboratorio 4 (`6AV1`)

Notebook: [`Laboratorio_4_ERV_6AV1.ipynb`](./Laboratorio_4_ERV_6AV1.ipynb)

### Descripción
Simula en tiempo real el movimiento de tres moléculas en un lienzo bidimensional de `800 × 600` píxeles durante `5,000` iteraciones ($\Delta t = 0.05$), renderizando cada fotograma con OpenCV y Pillow dentro del notebook.

### Moléculas simuladas

| Molécula | Átomos | Masa | Carga parcial | Longitud de enlace de equilibrio |
| :--- | :---: | :---: | :---: | :---: |
| Agua ($\text{H}_2\text{O}$) | O / H | 16.0 / 1.0 | −0.834 / +0.417 | 95.84 px (O–H) |
| Monóxido de carbono ($\text{CO}$) | C / O | 12.0 / 16.0 | +0.05 / −0.05 | 112.8 px (C–O) |
| Oxígeno molecular ($\text{O}_2$) | O / O | 16.0 / 16.0 | 0.0 / 0.0 | 121.0 px (O–O) |

### Modelo físico implementado
* **Integración del movimiento (MRUA / 2.ª Ley de Newton):**
  $$\vec{a} = \frac{\vec{F}}{m}, \qquad \vec{v}_{t+\Delta t} = \vec{v}_t + \vec{a}\,\Delta t, \qquad \vec{r}_{t+\Delta t} = \vec{r}_t + \vec{v}\,\Delta t + \frac{1}{2}\vec{a}\,(\Delta t)^2$$
* **Fuerza intramolecular (Ley de Hooke):**
  $$\vec{F}_s = -k_{\text{spring}}\,(r - d_{\text{eq}})\,\hat{u}$$
* **Fuerzas intermoleculares (Coulomb + término de corto alcance $1/r^6$):**
  $$\vec{F}_c = \left(\frac{k_c\, q_1 q_2}{r^2} - \frac{k_r}{r^6}\right)\hat{u}$$
* **Condiciones de frontera:** rebote inelástico contra los bordes del lienzo (`v *= -0.8`).

---

## 3. Simulación de Dinámica Molecular con GROMACS — Laboratorio 5

Notebook: [`Lab_Session_5_Molecular_Dynamics_Simulations.ipynb`](./Lab_Session_5_Molecular_Dynamics_Simulations.ipynb)

### Descripción
Implementa un flujo completo de **Dinámica Molecular (MD)** de una proteína en agua utilizando **GROMACS** y **Grace** en Google Colab, basado en el tutorial oficial de lisozima de [MDTutorials](http://www.mdtutorials.com/gmx/lysozyme/) (notebook base del Dr. Jorge Luis Rosas Trigueros, adaptado a una simulación de **0.25 ns**).

### Flujo de trabajo (Pipeline GROMACS)
1. **Instalación del entorno:** instala `gromacs` y `grace` mediante `apt-get` en Linux/Colab.
2. **Topología (`gmx pdb2gmx`):** genera la topología de la proteína con el campo de fuerza **CHARMM27** y modelo de agua **SPC** (`-ignh`).
3. **Caja, solvatación e iones (`editconf`, `solvate`, `genion`):** define una caja triclínica (`-d 0.5 -princ`), solvata con agua (`spc216.gro`) y neutraliza la carga neta con iones `NA`/`CL`.
4. **Minimización de energía — EM (`minim.mdp`):** relaja choques estéricos y grafica la energía potencial (`potential.svg`).
5. **Equilibración NVT (`nvt.mdp`):** estabiliza la temperatura a volumen constante (`5,000` pasos) y grafica `temperature.svg`.
6. **Equilibración NPT (`npt.mdp`):** estabiliza presión y densidad (`5,000` pasos) y grafica `pressure.svg` y `density.svg`.
7. **Producción MD (`md.mdp`):** corre una simulación de **0.25 ns** (`125,000` pasos de `2 fs`, guardando trayectoria cada `10 ps`).
8. **Post-procesamiento (`gmx trjconv`):** corrige condiciones periódicas de contorno (`-center -pbc whole` y `-pbc mol -ur compact`) para visualización 3D en [Mol* Viewer](https://molstar.org/viewer/).
9. **Análisis estructural:** genera gráficas SVG con `grace` para:
   - **RMSD** (`gmx rms`): estabilidad estructural respecto a la conformación inicial.
   - **Radio de giro** (`gmx gyrate`): compacidad global de la proteína.
   - **SASA** (`gmx sasa`): área superficial accesible al solvente.
   - **RMSF** (`gmx rmsf`): flexibilidad por residuo/átomo.

> **Nota de ejecución:** Asegúrate de descargar en la celda de entrada el archivo `.pdb` que coincida con el nombre usado en `gmx pdb2gmx` (por ejemplo, `!wget https://files.rcsb.org/download/1B03.pdb` o actualizar el argumento `-f` al archivo PDB elegido).

---

## 4. Generación de Secuencias Proteicas Aleatorias y Biopython — Laboratorio 6

Notebook: [`LAboratorio_6_Bio_ERV.ipynb`](./LAboratorio_6_Bio_ERV.ipynb)

### Descripción
Configura el entorno con **Biopython** (`Bio.Blast.NCBIWWW` y `Bio.Blast.NCBIXML`) y define la función `run_random_protein_blast(sequence_length=200)`, que genera una secuencia proteica aleatoria de 200 residuos a partir del alfabeto estándar de los 20 aminoácidos (`ACDEFGHIKLMNPQRSTVWY`) como entrada base para búsquedas de alineamiento con **BLAST (`blastp`)**.

### Componentes principales
* **Instalación e importaciones:** instala `biopython` e importa `random`, `NCBIWWW` y `NCBIXML`.
* **Generación de secuencia (`run_random_protein_blast`):** construye e imprime una secuencia aleatoria de longitud configurable (por defecto `200` aminoácidos).

> **Nota de ejecución:** En un entorno nuevo, ejecuta primero la celda `!pip install biopython` antes de la celda de importaciones (`from Bio.Blast import ...`). La función actual genera e imprime la secuencia aleatoria; la consulta remota a NCBI (`NCBIWWW.qblast`) queda lista para integrarse.

---

## 5. Ángulos Diedros ($\phi, \psi$) y Coordenadas de Carbono Alfa (`CA`) — Laboratorio 8

Notebook: [`Laboratorio_8_ERV.ipynb`](./Laboratorio_8_ERV.ipynb)

### Descripción
Utiliza el módulo estructural **`Bio.PDB`** de **Biopython** para descargar y analizar la estructura tridimensional de la proteína **ubiquitina (`1UBQ`, 76 residuos: `MET 0` a `GLY 75`)**, extrayendo los ángulos diedros $(\phi, \psi)$ del esqueleto peptídico (base para el diagrama de Ramachandran) y las coordenadas 3D de cada carbono alfa (`CA`).

### Flujo del código
1. **Instalación e importación:** instala `biopython` e importa `Bio.PDB`.
2. **Descarga y parseo (`PDBList` y `PDBParser`):** descarga la estructura en formato PDB y la carga con `PDBParser(QUIET=True).get_structure(...)`.
3. **Extracción geométrica (`PPBuilder`):**
   * Recorre la jerarquía estructural `model → chain → polypeptide → residue → atom`.
   * Construye los polipéptidos con `Bio.PDB.PPBuilder().build_peptides(chain)` y obtiene los ángulos torsionales $(\phi, \psi)$ en **radianes** mediante `poly.get_phi_psi_list()`.
   * Imprime por cada residuo su nombre, índice, par $(\phi, \psi)$ y las coordenadas cartesianas `[X, Y, Z]` (en Å) de su átomo `CA`.

> **Nota de ejecución:** En la celda de descarga (`retrieve_pdb_file`), utiliza un código PDB válido de 4 caracteres como `pdb_code="1UBQ"` (en lugar de `"GPX1"`, que corresponde a un símbolo de gen y devuelve error `403`) para generar el archivo `ub/pdb1ubq.ent` que lee la celda siguiente.

---

## Requisitos y Ejecución

### Requisitos generales
- Python 3.8+
- Jupyter Notebook o **Google Colab** (recomendado, especialmente para el Laboratorio 5 que utiliza `apt-get` para instalar `gromacs` y `grace`)
- Dependencias de Python (Labs 1, 4, 6 y 8):
  ```bash
  pip install numpy periodictable opencv-python pillow ipython jupyter biopython
  ```
- Herramientas del sistema (Lab 5 en Linux/Colab):
  ```bash
  sudo apt-get install gromacs grace
  ```

### Ejecución en Google Colab (recomendado)
1. Abre cualquiera de los archivos `.ipynb` en [Google Colab](https://colab.research.google.com/).
2. Ejecuta las celdas en orden secuencial.

### Ejecución local
```bash
git clone https://github.com/EnriqueVerde/Bioinformatica.git
cd Bioinformatica
pip install numpy periodictable opencv-python pillow ipython jupyter biopython
jupyter notebook
```
*(Para la práctica 1 en Windows sin `wget`, descarga `1B8Q.pdb` con `curl -O https://files.rcsb.org/download/1B8Q.pdb` en la carpeta del proyecto).*

---

## Autor

- **Enrique Ramírez Verde** (`6AV1`)
