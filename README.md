# Bioinformática — Prácticas de Laboratorio

Repositorio con prácticas y notebooks de laboratorio de **Bioinformática** en Python (Google Colab / Jupyter Notebook), abarcando análisis estructural de proteínas a partir de archivos PDB y simulación de dinámica molecular en 2D.

## Índice de Prácticas

| # | Práctica | Notebook | Temas principales |
| :-: | :--- | :--- | :--- |
| 1 | Análisis Estructural de `1B8Q` | [`Bioinformatica2_Laboratorio_sesion__EnriqueRamirezVerde.ipynb`](./Bioinformatica2_Laboratorio_sesion__EnriqueRamirezVerde.ipynb) | Lectura de archivos PDB, centroide geométrico y centro de masa (COM) con y sin hidrógenos |
| 2 | Simulación 2D de Dinámica Molecular (Lab 4) | [`Laboratorio_4_ERV_6AV1.ipynb`](./Laboratorio_4_ERV_6AV1.ipynb) | Dinámica molecular 2D de $\text{H}_2\text{O}$, $\text{CO}$ y $\text{O}_2$, Ley de Hooke, Coulomb y animación con OpenCV |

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

## Requisitos y Ejecución

### Requisitos generales
- Python 3.8+
- Jupyter Notebook o Google Colab
- Dependencias:
  ```bash
  pip install numpy periodictable opencv-python pillow ipython jupyter
  ```

### Ejecución en Google Colab (recomendado)
1. Abre cualquiera de los archivos `.ipynb` en [Google Colab](https://colab.research.google.com/).
2. Ejecuta las celdas en orden secuencial.

### Ejecución local
```bash
git clone https://github.com/EnriqueVerde/Bioinformatica.git
cd Bioinformatica
pip install numpy periodictable opencv-python pillow ipython jupyter
jupyter notebook
```
*(Para la práctica 1 en Windows sin `wget`, descarga `1B8Q.pdb` con `curl -O https://files.rcsb.org/download/1B8Q.pdb` en la carpeta del proyecto).*

---

## Autor

- **Enrique Ramírez Verde** (`6AV1`)
