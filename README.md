# OmbraQ4 — *L'ombra del beato regno* (*La Divina Commedia* → Q₄)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25847065.svg)](https://doi.org/10.5281/zenodo.25847065)

* **Autor:** Aimar Rollán-González
* **ORCID:** https://orcid.org/0009-0005-2969-1006
* **GitHub:** https://github.com/Aimarus22
* **Disponibilidad:** https://github.com/Aimarus22/OmbraQ4
* **Fecha:** Dic 2026

**Resumen:**
Obra de arte conceptual determinista y *Code Poetry* en Python. Toma los 100 cantos (14.233 versos, 549.486 bytes UTF-8) de *La Divina Commedia* de Dante Alighieri (Project Gutenberg `#1012`, Dominio Público), los introduce en el teseracto invisible $Q_4 = \{0,1\}^4$ (16 vértices, 32 aristas, 24 cuadrados, 8 cubos) y entrega al espectador únicamente su sombra comprimida. La maquinaria es transparente y reproducible al bit: una Transformada de Radon combinatoria sobre las caras de $Q_4$ en cinco capas (1 – 4 – 6 – 4 – 1) junto a una proyección octogonal de Coxeter–Petrie. El repositorio no busca ningún hallazgo científico ni atribuye geometría oculta a Dante; conserva únicamente la sombra binaria en 72 bytes (`ombra_shadow.bin`, factor 7.631,8:1), los datos en bruto y el script verificador para Termux. Concebida estrictamente como pieza artística y literaria, no como software utilitario.

**Keywords:** Code Poetry, Conceptual Art, Executable Oddities, Human in the Loop Creation, Tesseract, Q4 Hypercube, Combinatorial Radon Transform, Walsh-Hadamard Spectrum, Coxeter-Petrie Projection, Chaos Game IFS, Divine Comedy, Dante Alighieri, New Media Art, Termux

---

> *«O divina virtù, se mi ti presti / tanto che l'ombra del beato regno / segnata nel mio capo io manifesti»*  
> — Dante Alighieri, *Paradiso* I, 22–24

## 1. La metáfora y el dispositivo

En *Paradiso* I, 22–24, Dante dice que su poema no es el reino, sino la sombra que pudo quedar marcada en su cabeza. Aquí tomamos ese verso estrictamente como metáfora artística —sin atribuirle al texto medieval ninguna intención matemática ni código oculto— para montar un dispositivo determinista de compresión y pérdida:

* **Inmersión en $Q_4$ (sin modificar el poema):** Se limpia `pg1012.txt` de cabeceras editoriales y tabla de caracteres, verificando 100 cantos (34 + 33 + 33), 14.233 versos y estructura en *terza rima* ($3k + 1$). Cada byte UTF-8 del texto se parte en dos *nibbles* de 4 bits en $\{0,1\}^4$, produciendo 1.098.972 pasos deterministas sobre los 16 vértices del teseracto y una distribución empírica $p \in \mathbb{R}^{16}$.
* **La sombra visual sin alambres (Panel I):** Un Juego del Caos 4D determinista $\mathbf{p}_k = \frac{1}{2}(\mathbf{p}_{k-1} + \mathbf{v}(n_k))$ recorre el interior de $[-1, +1]^4$ y se proyecta directamente sobre el plano de Coxeter–Petrie de $B_4$ (una proyección octogonal simétrica). El espectador no ve el teseracto de alambre: únicamente la mancha de densidad proyectada de los 14.233 versos.
* **La sombra binaria pura (`ombra_shadow.bin` = 72 bytes):** El artefacto binario conserva exclusivamente la raíz Merkle de los 100 cantos (32 B) y las 5 coordenadas espectrales que sobreviven a los 8 cubos (`1 + 4`, 40 B). Las 11 dimensiones que mueren en $\ker(M_3)$ quedan físicamente fuera del archivo.

## 2. El mecanismo matemático: 16 – 32 – 24 – 8 – 1 sobre cinco capas (1 – 4 – 6 – 4 – 1)

Por dualidad de Pontryagin en $\mathbb{Z}_2^4$, tanto los 16 vértices del teseracto (ordenados por peso de Hamming a lo largo de la diagonal $(1,1,1,1)$) como los 16 modos ortonormales de Walsh–Hadamard $W = \frac{1}{4} H_2^{\otimes 4}$ (autovectores del Laplaciano $L = 4I - A$, autovalores $\lambda_L = 2d$) se agrupan en cinco capas de dimensiones **1 – 4 – 6 – 4 – 1** ($d = 0, 1, 2, 3, 4$).

Si $M_k$ es la matriz de incidencia de las $k$-caras del teseracto (16 vértices, 32 aristas, 24 cuadrados, 8 cubos, 1 hipercubo), `build_ombra.py` verifica desde cero que el operador de Gram de la Transformada de Radon combinatoria $M_k^T M_k$ diagonaliza exactamente en la base de Walsh–Hadamard con la fórmula cerrada:

$$W (M_k^T M_k) W^T = \mathrm{diag}\!\left(2^k \binom{4 - d}{k}\right), \qquad k, d \in \{0, 1, 2, 3, 4\}$$

Como $\binom{4 - d}{k} = 0$ en cuanto $k > 4 - d$, cada paso de la cascada aniquila exactamente una capa completa del espectro 1 – 4 – 6 – 4 – 1:

| Sombra ($k$) | Caras de Q₄ | Autovalores `[1, 4, 6, 4, 1]` | Rango | `ker(M_k)` | Sobrevive (Parseval) | Aniquilado |
|---|---|---|---:|---|---:|---:|
| `k = 0` | 16 Vértices | `[1, 1, 1, 1, 1]` | 16 / 16 | 0 dims | 100,00 % | 0,00 % |
| `k = 1` | 32 Aristas | `[8, 6, 4, 2, 0]` | 15 / 16 | 1 dim (capa `d = 4`) | 93,69 % | 6,31 % |
| `k = 2` | 24 Cuadrados | `[24, 12, 4, 0, 0]` | 11 / 16 | 5 dims (capas `d = 3, 4`) | 86,00 % | 14,00 % |
| **`k = 3`** | **8 Cubos (frontera 3D)** | **`[32, 8, 0, 0, 0]`** | **5 / 16** | **11 dims (capas `d = 2, 3, 4`)** | **51,76 %** | **48,24 %** |
| `k = 4` | 1 Hipercubo | `[16, 0, 0, 0, 0]` | 1 / 16 | 15 dims | 0,00 % | 100,00 % |

## 3. Qué sale al pasar `pg1012.txt` por el filtro

Esto es una obra conceptual, no un descubrimiento científico ni una lectura esotérica del texto. Al pasar la *Commedia* por el filtro binario del teseracto aparecen estos observables concretos:

* **Descenso progresivo de entropía del *Inferno* al *Paradiso*** ($\rho = -0,469$, $p = 8,58 \times 10^{-7}$; Kruskal–Wallis $H = 23,16$, $p = 9,36 \times 10^{-6}$): *Inferno* `3,4533` bits → *Purgatorio* `3,4437` bits → *Paradiso* `3,4336` bits. Los datos de `ombra_cantos.csv` confirman que la tendencia es real y robusta, y probablemente refleja un cambio estilístico conocido entre cánticas (menos diálogo, exclamaciones y variedad consonántica brusca conforme el poema pasa del tono áspero del *Inferno* al registro más fluido y repetitivo del *Paradiso*), solo que observado a través del filtro curioso de los *nibbles* binarios.
* **Coordenada negativa en la sombra de mínima norma (`v = 1001`):** En el texto original los 16 vértices tienen frecuencia positiva ($p(v) > 0$), pero al proyectar $p$ sobre los 8 cubos ($M_3$) y reconstruir su sombra lineal mínima $P_3(p) = M_3^+ M_3 p$, el vértice `1001` (`v = 9`) cae a **`-0,02003`** (frente al `+0,05189` real). Es un artefacto matemático directo de aplastar 16 dimensiones en 5 sin restricción de no negatividad: la sombra ni siquiera conserva la forma de una distribución válida.
* **Ocupación en $2^{16} = 65.536$:** De los 65.536 bloques posibles de 2 bytes, los 14.233 versos de esta edición tocan `1.024` ($2^{10}$, exactamente $1/64 = 1,5625\ \%$, dejando 64.512 estados vacíos). Cualquier texto en lengua natural UTF-8 ocupa una fracción minúscula de $2^{16}$; que en este archivo caiga justo en $2^{10}$ es una curiosidad aritmética del fichero concreto.
* **Rango de pérdida en $\ker(M_3)$:** La fracción de estructura que se pierde al pasar a los 8 cubos permanece prácticamente plana a lo largo de toda la obra (en torno al 48 %, sin tendencia significativa entre cánticas: $\rho = -0,085$, $p = 0,40$). Sus extremos de fluctuación caen en *Paradiso* XXIX (44,50 %), *Paradiso* XXX (50,68 %) e *Inferno* XXXIII (50,72 %).

## 4. Reproducción y auditoría bit a bit

Requiere únicamente Python 3.10+ (biblioteca estándar, cero paquetes externos, probado en Linux y Termux) y el archivo de dominio público `pg1012.txt` (*La Divina Commedia*, Project Gutenberg `#1012`, no incluido deliberadamente en el repositorio).

```bash
# 1. Comprobar que tu copia de Project Gutenberg #1012 coincide al bit
sha256sum pg1012.txt
# Esperado: 568035b4af7bda4f69f8ed5dea160f59bcf5b9371c7f2a62a97f94b826c0c1c6

# 2. Verificar todos los artefactos sin sobrescribirlos
python3 build_ombra.py pg1012.txt --verify

# 3. O regenerar la sombra completa desde cero
python3 build_ombra.py pg1012.txt
```

**Huellas SHA-256 verificadas:**

* `pg1012.txt` (fuente externa PD, no incluida): `568035b4af7bda4f69f8ed5dea160f59bcf5b9371c7f2a62a97f94b826c0c1c6`
* `ombra_cantos.csv` (100 × 19 columnas FAIR): `975f08d12a8f7fe955f02d1996a4a9b541a441e92a00611584267f44202c40af`
* `ombra_q4.csv` (16 × 14 columnas FAIR): `d08f12316b9ea188e9fc338f2aed5f3607ddc9abbc402c10c88bc1c0457d4a83`
* `ombra_shadow.txt` (sombra Unicode + auditoría): `bd7674d074e071887ed84976abc98dd4ee01a776f3713b720e7c3a95b7d65886`
* `ombra_shadow.bin` (72 bytes): `6bfa6c1f0f9086125c2cf271d9fb7270db071c32c6b3f28926e50889e96e49a3`
* Núcleo Merkle (100 cantos): `04cfdf5328b6989cdbe9ed04fb640ec2aada596784d9cdc9f96549339dc4c954`

---

## CRediT (Contributor Roles Taxonomy)

* **Aimar Rollán-González:** Concepto original, dirección artística, selección de fuente primaria, validación y haiku final.

## Agradecimientos y declaración de uso de IA

* A Dante Alighieri, genio admirado del Renacimiento, y a Project Gutenberg (`#1012`): por el texto italiano en dominio público.
* A Johann Radon, Joseph L. Walsh y H. S. M. Coxeter: por crear (o descubrir) la tomografía discreta, la base ortonormal en cinco capas y el plano de proyección octogonal.
* A una LLM: por el desarrollo del script determinista en Python puro y la placa visual de la sombra bajo dirección humana (*Human in the loop*).
* A Termux y Python: por destilar un poema de catorce mil versos en setenta y dos bytes desde un teléfono de bolsillo.
* A mi insomnio. Pero después de la polisomnografía y de los consejos de mi doctora, me temo que reduciré la frecuencia y el número de estas excentricidades. Necesito una cura de sueño larga.

## Licencia y exención de responsabilidad

La totalidad de este repositorio (`build_ombra.py`, `ombra_cantos.csv`, `ombra_q4.csv`, `ombra_shadow.txt`, `ombra_shadow.bin`, `README.md` y el haiku final) constituye una obra unitaria de arte conceptual bajo licencia **[CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/deed.es)** (ver `LICENSE.md`).

**Aviso:** Esta obra se publica exclusivamente como pieza de arte conceptual y *Code Poetry*, «tal cual» (*as-is*), sin garantía de funcionamiento ni idoneidad técnica. Cualquier ejecución del script o reutilización técnica de los artefactos corre bajo la exclusiva responsabilidad de quien la ejecute.

## Haiku: En busca de Bice a través de sombras de bits

> Largo y escabroso  
> es el sendero oculto;  
> mariposa última.
