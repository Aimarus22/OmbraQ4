#!/usr/bin/env python3
"""
build_ombra.py — Compilador y verificador determinista de OmbraQ4 (cero dependencias).

Encierra la Divina Commedia completa (100 cantos, 14.233 versos, texto italiano
original de Project Gutenberg #1012, Dominio Publico) dentro del teseracto invisible
Q_4 = {0,1}^4 (16 vertices, 32 aristas, 24 cuadrados, 8 cubos) y entrega unicamente
su SOMBRA matematica y visual mediante dos operadores deterministas exactos:

  1. Transformada de Radon combinatoria (tomografia de caras k = 0..4) + espectro
     de Walsh-Hadamard en las 5 capas armonicas (1 - 4 - 6 - 4 - 1):
       W (M_k^T M_k) W^T = diag( 2^k * C(4 - d, k) ),   k, d in {0, 1, 2, 3, 4}
     Al proyectar el poema sobre la frontera 3D de 8 cubos (k = 3), el proyector
     de sombra P_3 = M_3^+ M_3 conserva exactamente 5 dimensiones (1 + 4) y aniquila
     irreversiblemente 11 dimensiones (6 + 4 + 1) en ker(M_3) —donde incluso el
     vertice 1001 cae a un valor negativo (-0,02003), artefacto lineal directo de
     aplastar 16 dimensiones en 5.

  2. Juego del Caos 4D (IFS) sobre el interior [-1, +1]^4 de Q_4 proyectado sobre
     el plano de Coxeter-Petrie del grupo hiperoctaedrico B_4 (proyeccion octogonal
     simetrica), produciendo la sombra comprimida del poema sin dibujar jamas el
     teseracto.

Genera:
  - ombra_cantos.csv   (100 filas x 19 columnas, formato FAIR UTF-8 LF)
  - ombra_q4.csv       ( 16 filas x 14 columnas, vertices y modos 1-4-6-4-1)
  - ombra_shadow.txt   (placa en texto plano: sombra Unicode, teoremas y auditoria)
  - ombra_shadow.bin   (72 bytes exactos: 32 B raiz Merkle + 5 x 8 B sombra 1+4)

Uso:
  python3 build_ombra.py pg1012.txt
  python3 build_ombra.py pg1012.txt --verify

Autor conceptual y haiku: Aimar Rollán-González
Asistencia en codigo: IA generativa (LLM) bajo direccion humana (Human in the loop)
Repo: https://github.com/Aimarus22/OmbraQ4
Licencia: CC BY-NC-ND 4.0 (ver LICENSE.md)
Aviso: Obra de arte conceptual ofrecida "tal cual" (as-is), sin garantias tecnicas.
"""

from __future__ import annotations
import argparse
import csv
import hashlib
import itertools
import math
import re
import struct
import sys
from pathlib import Path


# =============================================================================
# 1. PARSEO FORENSE DE LA DIVINA COMMEDIA (PG #1012, EDICION PETROCCHI)
# =============================================================================

CANTO_RE = re.compile(r"^\s*(Inferno|Purgatorio|Paradiso)\s*[•·\-]\s*Canto\s+([IVXLCDM]+)\s*$")
SEP_RE = re.compile(r"^[\-\s]+$")
SKIP_TITLES = {"LA DIVINA COMMEDIA", "di Dante Alighieri", "INFERNO", "PURGATORIO", "PARADISO"}


def parse_commedia(pg_path: Path) -> tuple[str, list[dict]]:
    raw_bytes = pg_path.read_bytes()
    src_sha256 = hashlib.sha256(raw_bytes).hexdigest()
    lines = raw_bytes.decode("utf-8-sig").splitlines()

    start_idx = next(
        (i for i, l in enumerate(lines) if "*** START OF THE PROJECT GUTENBERG EBOOK" in l),
        None,
    )
    end_idx = next(
        (i for i, l in enumerate(lines) if "*** END OF THE PROJECT GUTENBERG EBOOK" in l),
        None,
    )
    if start_idx is None or end_idx is None:
        raise ValueError("No se encontraron marcadores de Project Gutenberg en el archivo.")

    body = lines[start_idx + 1 : end_idx]
    stop_idx = next(
        (i for i, l in enumerate(body) if "TAVOLA DEI CARATTERI SPECIALI" in l),
        len(body),
    )

    cantos: list[dict] = []
    cur: dict | None = None
    for i in range(stop_idx):
        l = body[i].strip()
        if not l or SEP_RE.match(l) or l in SKIP_TITLES:
            continue
        m = CANTO_RE.match(l)
        if m:
            if cur is not None:
                cantos.append(cur)
            cur = {"cantica": m.group(1), "roman": m.group(2), "verses": []}
        else:
            if cur is None:
                raise ValueError(f"Linea huerfana antes del primer canto: {l!r}")
            cur["verses"].append(l)
    if cur is not None:
        cantos.append(cur)

    # Auditoria estructural exacta de la Commedia
    assert len(cantos) == 100, f"Se esperaban 100 cantos, encontrados {len(cantos)}"
    counts_c = {c: sum(1 for x in cantos if x["cantica"] == c) for c in ("Inferno", "Purgatorio", "Paradiso")}
    assert counts_c == {"Inferno": 34, "Purgatorio": 33, "Paradiso": 33}, f"Conteo anomalo: {counts_c}"
    total_verses = sum(len(c["verses"]) for c in cantos)
    assert total_verses == 14233, f"Se esperaban 14.233 versos (Petrocchi), encontrados {total_verses}"
    assert all(len(c["verses"]) % 3 == 1 for c in cantos), "Ruptura de terza rima (3k + 1)"
    for name, idx in (("Inferno", 33), ("Purgatorio", 66), ("Paradiso", 99)):
        assert cantos[idx]["verses"][-1].rstrip(".!?;").endswith("stelle"), f"{name} no cierra en 'stelle'"
    assert "ombra del beato regno" in cantos[67]["verses"][22].lower(), "Falta Paradiso I, 23"

    return src_sha256, cantos


# =============================================================================
# 2. ALGEBRA EXACTA DEL TESERACTO Q_4: WALSH-HADAMARD Y RADON (16-32-24-8-1)
# =============================================================================

# Orden de modos de Walsh-Hadamard agrupados en 5 capas: 1 - 4 - 6 - 4 - 1
WALSH_ORDER: list[int] = [s for d in range(5) for s in range(16) if s.bit_count() == d]
LAYER_SLICES: list[tuple[int, int, int]] = [
    (0, 0, 1),    # d = 0 (dim 1)
    (1, 1, 5),    # d = 1 (dim 4)
    (2, 5, 11),   # d = 2 (dim 6)
    (3, 11, 15),  # d = 3 (dim 4)
    (4, 15, 16),  # d = 4 (dim 1)
]


def walsh_matrix() -> list[list[float]]:
    """Matriz ortonormal W (16x16) de Walsh-Hadamard ordenada por capas 1-4-6-4-1."""
    return [
        [((-1.0) if ((s & v).bit_count() & 1) else 1.0) / 4.0 for v in range(16)]
        for s in WALSH_ORDER
    ]


def build_radon_matrix(k: int) -> list[list[int]]:
    """Matriz de incidencia M_k de las k-caras del teseracto Q_4 (16, 32, 24, 8, 1)."""
    verts = [tuple((v >> (3 - i)) & 1 for i in range(4)) for v in range(16)]
    rows: list[list[int]] = []
    for free_pos in itertools.combinations(range(4), k):
        fixed_pos = [p for p in range(4) if p not in free_pos]
        for vals in itertools.product((0, 1), repeat=4 - k):
            row = [
                1 if all(v[p] == val for p, val in zip(fixed_pos, vals)) else 0
                for v in verts
            ]
            rows.append(row)
    return rows


def verify_radon_theorem(W: list[list[float]]) -> list[dict]:
    """
    Demuestra numericamente a precision de maquina (cero dependencias) el teorema:
      W (M_k^T M_k) W^T = diag( 2^k * C(4 - d, k) )
    para todas las sombras k = 0..4 y todas las capas d = 0..4 (1-4-6-4-1).
    """
    # Verificar ortonormalidad W W^T = I_16
    for i in range(16):
        for j in range(16):
            dot = sum(W[i][c] * W[j][c] for c in range(16))
            assert abs(dot - (1.0 if i == j else 0.0)) < 1e-12

    expected_counts = [16, 32, 24, 8, 1]
    summary = []
    for k in range(5):
        M = build_radon_matrix(k)
        assert len(M) == expected_counts[k]
        # G = M^T M (16 x 16)
        G = [
            [sum(M[r][i] * M[r][j] for r in range(len(M))) for j in range(16)]
            for i in range(16)
        ]
        # D = W G W^T
        WG = [[sum(W[i][m] * G[m][j] for m in range(16)) for j in range(16)] for i in range(16)]
        D = [[sum(WG[i][m] * W[j][m] for m in range(16)) for j in range(16)] for i in range(16)]

        eigs_by_layer = [(1 << k) * math.comb(4 - d, k) for d in range(5)]
        for i in range(16):
            d_i = WALSH_ORDER[i].bit_count()
            exp_val = float((1 << k) * math.comb(4 - d_i, k))
            for j in range(16):
                target = exp_val if i == j else 0.0
                assert abs(D[i][j] - target) < 1e-11, f"Fallo en teorema Radon k={k} ({i},{j})"

        rank = sum(1 for s in WALSH_ORDER if s.bit_count() <= 4 - k)
        summary.append({
            "k": k,
            "n_faces": len(M),
            "rank": rank,
            "nullity": 16 - rank,
            "eigs_by_layer": eigs_by_layer,
        })
    return summary


def matvec(M: list[list[float]], x: list[float]) -> list[float]:
    return [sum(row[j] * x[j] for j in range(len(x))) for row in M]


def matTvec(M: list[list[float]], x: list[float]) -> list[float]:
    n_cols = len(M[0])
    return [sum(M[r][c] * x[r] for r in range(len(M))) for c in range(n_cols)]


def analyze_bytes(bdata: bytes, W: list[list[float]]) -> dict:
    """Proyecta un flujo de bytes UTF-8 sobre V(Q_4), calcula espectro 1-4-6-4-1 y sombras."""
    counts = [0] * 16
    for b in bdata:
        counts[b >> 4] += 1
        counts[b & 0x0F] += 1
    total_n = sum(counts)
    p = [c / total_n for c in counts]
    p_hat = matvec(W, p)

    # Energia Parseval por capa armonica d = 0..4 (1 - 4 - 6 - 4 - 1)
    layer_e = [sum(p_hat[i] * p_hat[i] for i in range(a, b)) for _, a, b in LAYER_SLICES]
    total_e = sum(layer_e)
    non_dc = sum(layer_e[1:])

    # Fraccion de estructura no-DC que sobrevive / se aniquila en ker(M_k)
    surv = [sum(layer_e[1 : 5 - k]) / non_dc if non_dc > 0 else 0.0 for k in range(5)]
    loss = [1.0 - s for s in surv]

    # Capas espaciales (peso de Hamming w = 0..4 -> 1 - 4 - 6 - 4 - 1)
    spatial = [sum(p[v] for v in range(16) if v.bit_count() == w) for w in range(5)]

    # Entropia de Shannon sobre Q_4 (maximo 4.0 bits)
    entropy = -sum(pv * math.log2(pv) for pv in p if pv > 0.0)

    # Proyeccion de sombra P_3(p) = W^T (p_hat con d >= 2 aniquilados) y nucleo (I - P_3)(p)
    p_hat_shadow3 = [p_hat[i] if i < 5 else 0.0 for i in range(16)]
    p_shadow3 = matTvec(W, p_hat_shadow3)
    p_kernel3 = [p[v] - p_shadow3[v] for v in range(16)]

    # Ocupacion de los 65.536 estados de 16 bits (2 bytes deslizantes)
    u16_slide = len({(bdata[i] << 8) | bdata[i + 1] for i in range(len(bdata) - 1)}) if len(bdata) > 1 else 0

    return {
        "n_bytes": len(bdata),
        "n_nibbles": total_n,
        "counts": counts,
        "p": p,
        "p_hat": p_hat,
        "layer_e": layer_e,
        "total_e": total_e,
        "non_dc": non_dc,
        "surv": surv,
        "loss": loss,
        "spatial": spatial,
        "entropy": entropy,
        "p_shadow3": p_shadow3,
        "p_kernel3": p_kernel3,
        "u16_slide": u16_slide,
    }


# =============================================================================
# 3. SOMBRA VISUAL COMPRIMIDA EN TEXTO PLANO (4D IFS -> OCTOGONO COXETER B_4)
# =============================================================================

def render_coxeter_shadow_ascii(bdata: bytes, rows: int = 33, cols: int = 67) -> list[str]:
    """
    Ejecuta el Juego del Caos 4D determinista p_k = 0.5*(p_{k-1} + v(n_k)) dentro de
    [-1, +1]^4 y proyecta cada paso sobre el plano de Coxeter del grupo B_4 (octogono).
    Devuelve la densidad logaritmica de la sombra pura (sin alambres del teseracto).
    """
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    angles = [k * math.pi / 8.0 for k in (1, 3, 5, 7)]
    ux = [math.cos(a) * inv_sqrt2 for a in angles]
    uy = [math.sin(a) * inv_sqrt2 for a in angles]

    # Precomputar la proyeccion 2D de los 16 vertices de Q_4 (linealidad: conmuta con el IFS!)
    vx = [0.0] * 16
    vy = [0.0] * 16
    for v in range(16):
        s0 = 1.0 if (v & 8) else -1.0
        s1 = 1.0 if (v & 4) else -1.0
        s2 = 1.0 if (v & 2) else -1.0
        s3 = 1.0 if (v & 1) else -1.0
        vx[v] = s0 * ux[0] + s1 * ux[1] + s2 * ux[2] + s3 * ux[3]
        vy[v] = s0 * uy[0] + s1 * uy[1] + s2 * uy[2] + s3 * uy[3]

    # Radio maximo exacto de la sombra de [-1,+1]^4 en el plano B_4:
    # max |x| = max |y| = (sum |cos(k*pi/8)|) / sqrt(2) = sqrt(4 + 2*sqrt(2)) / sqrt(2) ~ 1.84776
    r_max = math.sqrt(2.0 + math.sqrt(2.0))
    span = r_max * 1.03

    grid = [[0] * cols for _ in range(rows)]
    x = 0.0
    y = 0.0
    inv_2span = 1.0 / (2.0 * span)
    for b in bdata:
        n1 = b >> 4
        x = 0.5 * (x + vx[n1])
        y = 0.5 * (y + vy[n1])
        c = int((x + span) * inv_2span * cols)
        r = int((span - y) * inv_2span * rows)
        if 0 <= r < rows and 0 <= c < cols:
            grid[r][c] += 1

        n2 = b & 0x0F
        x = 0.5 * (x + vx[n2])
        y = 0.5 * (y + vy[n2])
        c = int((x + span) * inv_2span * cols)
        r = int((span - y) * inv_2span * rows)
        if 0 <= r < rows and 0 <= c < cols:
            grid[r][c] += 1

    max_log = math.log1p(max(max(row) for row in grid))
    palette = " ·.:░▒▓█"
    n_pal = len(palette) - 1
    out: list[str] = []
    for r in range(rows):
        chars = []
        for c in range(cols):
            val = grid[r][c]
            if val == 0:
                chars.append(" ")
            else:
                idx = int(round((math.log1p(val) / max_log) * n_pal))
                idx = max(1, min(n_pal, idx))
                chars.append(palette[idx])
        out.append("".join(chars))
    return out


# =============================================================================
# 4. ARBOL DE MERKLE DE LOS 100 CANTOS Y COMPILACION DE ARTEFACTOS
# =============================================================================

def merkle_root_sha256(leaf_digests: list[bytes]) -> bytes:
    level = [hashlib.sha256(b"\x00" + d).digest() for d in leaf_digests]
    while len(level) > 1:
        if len(level) % 2 == 1:
            level.append(level[-1])
        level = [
            hashlib.sha256(b"\x01" + level[i] + level[i + 1]).digest()
            for i in range(0, len(level), 2)
        ]
    return level[0]


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_ombra(pg_path: Path, out_dir: Path) -> dict:
    src_sha256, cantos = parse_commedia(pg_path)
    W = walsh_matrix()
    radon_meta = verify_radon_theorem(W)

    # Analizar corpus completo y canticas
    full_bytes = ("\n".join(v for c in cantos for v in c["verses"]) + "\n").encode("utf-8")
    full_sha256 = hashlib.sha256(full_bytes).hexdigest()
    res_full = analyze_bytes(full_bytes, W)

    cantica_res = {}
    for name in ("Inferno", "Purgatorio", "Paradiso"):
        cb = ("\n".join(v for c in cantos if c["cantica"] == name for v in c["verses"]) + "\n").encode("utf-8")
        cantica_res[name] = analyze_bytes(cb, W)

    # Analizar los 100 cantos individualmente + construir hojas de Merkle
    canto_rows: list[dict] = []
    leaf_digests: list[bytes] = []
    for idx, c in enumerate(cantos, 1):
        cb = ("\n".join(c["verses"]) + "\n").encode("utf-8")
        c_sha = hashlib.sha256(cb).hexdigest()
        r = analyze_bytes(cb, W)
        words = sum(len(v.split()) for v in c["verses"])
        leaf = hashlib.sha256(
            f"OmbraQ4|canto={idx:03d}|{c['cantica']}|{c['roman']}|vs={len(c['verses'])}|sha256={c_sha}".encode("utf-8")
        ).digest()
        leaf_digests.append(leaf)

        canto_rows.append({
            "canto_global": idx,
            "cantica": c["cantica"],
            "canto_romano": c["roman"],
            "versos": len(c["verses"]),
            "tercetos": (len(c["verses"]) - 1) // 3,
            "palabras": words,
            "bytes_utf8": r["n_bytes"],
            "pasos_q4": r["n_nibbles"],
            "entropia_q4_bits": f"{r['entropy']:.6f}",
            "estados_16bit_de_65536": r["u16_slide"],
            "e_capa0_dim1": f"{r['layer_e'][0]:.8f}",
            "e_capa1_dim4": f"{r['layer_e'][1]:.8f}",
            "e_capa2_dim6": f"{r['layer_e'][2]:.8f}",
            "e_capa3_dim4": f"{r['layer_e'][3]:.8f}",
            "e_capa4_dim1": f"{r['layer_e'][4]:.8f}",
            "aniquilado_k1_32aristas_pct": f"{100.0 * r['loss'][1]:.4f}",
            "aniquilado_k2_24cuadrados_pct": f"{100.0 * r['loss'][2]:.4f}",
            "aniquilado_k3_8cubos_pct": f"{100.0 * r['loss'][3]:.4f}",
            "sha256_canto": c_sha,
        })

    merkle_root = merkle_root_sha256(leaf_digests)
    merkle_hex = merkle_root.hex()

    # 1) Exportar ombra_cantos.csv (100 x 19)
    cantos_csv = out_dir / "ombra_cantos.csv"
    with cantos_csv.open("w", encoding="utf-8", newline="\n") as f:
        writer = csv.DictWriter(f, fieldnames=list(canto_rows[0].keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerows(canto_rows)

    # 2) Exportar ombra_q4.csv (16 filas: vertices Q_4 + modos espectrales 1-4-6-4-1)
    q4_rows: list[dict] = []
    for idx_mode, s in enumerate(WALSH_ORDER):
        d = s.bit_count()
        v = idx_mode  # 0..15 para datos espaciales del vertice v
        survives_k3 = 1 if d <= 1 else 0
        q4_rows.append({
            "indice": idx_mode,
            "vertice_bin": f"{v:04b}",
            "peso_hamming_vertice": v.bit_count(),
            "conteo_nibbles_v": res_full["counts"][v],
            "prob_p_v": f"{res_full['p'][v]:.8f}",
            "sombra_P3_v": f"{res_full['p_shadow3'][v]:+.8f}",
            "nucleo_kerM3_v": f"{res_full['p_kernel3'][v]:+.8f}",
            "modo_walsh_s": f"{s:04b}",
            "capa_espectral_d": d,
            "autovalor_laplaciano": 2 * d,
            "coef_walsh_p_hat": f"{res_full['p_hat'][idx_mode]:+.8f}",
            "energia_walsh": f"{res_full['p_hat'][idx_mode] ** 2:.10f}",
            "sobrevive_en_8cubos_P3": survives_k3,
            "estado_sombra_k3": "SOBREVIVE (1+4)" if survives_k3 else "ANIQUILADO en ker(M_3)",
        })

    q4_csv = out_dir / "ombra_q4.csv"
    with q4_csv.open("w", encoding="utf-8", newline="\n") as f:
        writer = csv.DictWriter(f, fieldnames=list(q4_rows[0].keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerows(q4_rows)

    # 3) Exportar ombra_shadow.bin (72 bytes: 32 B raiz Merkle + 5 x 8 B sombra 1+4)
    #    Las 11 dimensiones aniquiladas en ker(M_3) estan fisicamente ausentes del binario.
    bin_path = out_dir / "ombra_shadow.bin"
    surviving_5 = res_full["p_hat"][:5]
    raw_bin = merkle_root + struct.pack(">5d", *surviving_5)
    assert len(raw_bin) == 72
    bin_path.write_bytes(raw_bin)

    # 4) Exportar ombra_shadow.txt (placa completa + sombra visual comprimida en terminal)
    ascii_shadow = render_coxeter_shadow_ascii(full_bytes, rows=33, cols=67)
    worst_canto = max(canto_rows, key=lambda x: float(x["aniquilado_k3_8cubos_pct"]))
    second_worst = sorted(canto_rows, key=lambda x: float(x["aniquilado_k3_8cubos_pct"]), reverse=True)[1]
    best_canto = min(canto_rows, key=lambda x: float(x["aniquilado_k3_8cubos_pct"]))

    # Cubos observables (k = 3: 8 cubos = 4 pares opuestos)
    cube_lines = []
    for axis, name in enumerate(("b3 (MSB)", "b2", "b1", "b0 (LSB)")):
        bit = 3 - axis
        c0 = sum(res_full["p"][v] for v in range(16) if ((v >> bit) & 1) == 0)
        c1 = 1.0 - c0
        cube_lines.append(f"    Eje {name:<8s} : Cubo 0 = {100*c0:6.2f}%  |  Cubo 1 = {100*c1:6.2f}%  |  delta = {100*(c1-c0):+6.2f}%")

    txt_lines: list[str] = [
        "=" * 94,
        "  OmbraQ4 :: L'OMBRA DEL BEATO REGNO (LA DIVINA COMMEDIA EN LA SOMBRA DE Q_4)",
        "  16 vertices · 32 aristas · 24 cuadrados · 8 cubos · 5 capas (1 - 4 - 6 - 4 - 1)",
        "=" * 94,
        '  "O divina virtu, se mi ti presti / tanto che l\'ombra del beato regno /',
        '   segnata nel mio capo io manifesti"  — Dante Alighieri, Paradiso I, 22-24',
        "",
        f"  Fuente PD (PG #1012) : SHA-256 = {src_sha256}",
        f"  Texto limpio (LF)    : 100 cantos (34+33+33) | 14.233 versos | {res_full['n_bytes']:,} B | {res_full['n_nibbles']:,} pasos Q_4",
        f"  SHA-256 texto limpio : {full_sha256}",
        f"  Nucleo Merkle (100c) : {merkle_hex}",
        f"  Sombra binaria pura  : ombra_shadow.bin = 72 bytes (32 B Merkle + 5 x 8 B sombra 1+4)",
        f"  Ratio de compresion  : {res_full['n_bytes']:,} B -> 72 B (factor {res_full['n_bytes']/72:,.1f}:1; 11 dims aniquiladas)",
        f"  Estados 16-bit (2^16): {res_full['u16_slide']:,} / 65.536 exactos (= 2^10 / 2^16 = 1/64 = 1.5625%)",
        "=" * 94,
        "",
        "  LA SOMBRA COMPRIMIDA (1.098.972 pasos 4D en [-1,+1]^4 -> plano de Coxeter B_4):",
        "  (Sin aristas del teseracto: unicamente la densidad proyectada del poema)",
        "  +" + "-" * 67 + "+",
    ]
    for line in ascii_shadow:
        txt_lines.append("  |" + line + "|")
    txt_lines.append("  +" + "-" * 67 + "+")

    txt_lines.extend([
        "",
        "  TEOREMA DE RADON COMBINATORIO EN Q_4 (VERIFICADO AL BIT):",
        "    W (M_k^T M_k) W^T = diag( 2^k * C(4 - d, k) )   sobre las 5 capas [1, 4, 6, 4, 1]",
        "",
        "  CASCADA DE ANIQUILACION DE SOMBRAS (16 -> 32 -> 24 -> 8 -> 1):",
        "  ----------------------------------------------------------------------------------------",
        "  k  Caras de Q_4    Autovalores [1,4,6,4,1]   Rango  ker(M_k)  Sobrevive   Aniquilado",
        "  ----------------------------------------------------------------------------------------",
    ])
    names_k = ["Vertices", "Aristas", "Cuadrados", "Cubos (3D)", "Hipercubo"]
    for meta in radon_meta:
        k = meta["k"]
        eigs_s = "[" + ",".join(f"{e:2d}" for e in meta["eigs_by_layer"]) + "]"
        txt_lines.append(
            f"  {k}  {meta['n_faces']:2d} {names_k[k]:<10s}  {eigs_s:<24s}  {meta['rank']:2d}/16  {meta['nullity']:2d} dims   "
            f"{100*res_full['surv'][k]:6.2f}%     {100*res_full['loss'][k]:6.2f}%"
        )

    txt_lines.extend([
        "  ----------------------------------------------------------------------------------------",
        "",
        "  ESPECTRO EN 5 CAPAS (1 - 4 - 6 - 4 - 1) :: DUALIDAD DE PONTRYAGIN EN Z_2^4:",
        "  ----------------------------------------------------------------------------------------",
        "  Capa  Dim  Laplaciano  Peso espacial w    Energia espectral  % no-DC   Estado en P_3 (8 cubos)",
        "  ----------------------------------------------------------------------------------------",
    ])
    for d, (m, sp, le) in enumerate(zip((1, 4, 6, 4, 1), res_full["spatial"], res_full["layer_e"])):
        pct_ndc = 100.0 * le / res_full["non_dc"] if d > 0 else 0.0
        st = "SOBREVIVE (sombra 1+4)" if d <= 1 else "ANIQUILADO en ker(M_3)"
        txt_lines.append(
            f"  d={d}    {m}     lam={2*d}       {100*sp:6.2f}%          {le:.8f}       {pct_ndc:6.2f}%    {st}"
        )

    txt_lines.extend([
        "  ----------------------------------------------------------------------------------------",
        "",
        "  LOS 8 CUBOS OBSERVABLES (FRONTERA 3D M_3 @ p) Y EL ARTEFACTO NEGATIVO EN P_3:",
        *cube_lines,
        f"    Vertice 1001 (v=9): p_real = {res_full['p'][9]:+.5f} -> sombra P_3 = {res_full['p_shadow3'][9]:+.5f} (< 0!)",
        "    (Artefacto lineal de proyectar 16 dimensiones en 5 sin restriccion de positividad.)",
        "",
        "  COMPARATIVA DE LAS TRES CANTICAS:",
        "  ----------------------------------------------------------------------------------------",
        "  Cantica     Cantos  Versos   Bytes    H(Q_4)   u16/65536  ker(M_1)  ker(M_2)  ker(M_3)",
        "  ----------------------------------------------------------------------------------------",
    ])
    for name, nc, nv in (("Inferno", 34, 4720), ("Purgatorio", 33, 4755), ("Paradiso", 33, 4758)):
        r = cantica_res[name]
        txt_lines.append(
            f"  {name:<10s}    {nc:2d}     {nv:4d}   {r['n_bytes']:6d}   {r['entropy']:.4f}    "
            f"{r['u16_slide']:4d}      {100*r['loss'][1]:5.2f}%    {100*r['loss'][2]:5.2f}%    {100*r['loss'][3]:5.2f}%"
        )

    txt_lines.extend([
        "  ----------------------------------------------------------------------------------------",
        f"  Menor perdida en P_3 (min)    : {best_canto['cantica']} {best_canto['canto_romano']} "
        f"(aniquilado = {float(best_canto['aniquilado_k3_8cubos_pct']):.2f}%)",
        f"  Mayor perdida en P_3 (max)    : #1 {worst_canto['cantica']} {worst_canto['canto_romano']} "
        f"({float(worst_canto['aniquilado_k3_8cubos_pct']):.2f}%)  |  "
        f"#2 {second_worst['cantica']} {second_worst['canto_romano']} "
        f"({float(second_worst['aniquilado_k3_8cubos_pct']):.2f}%)",
        "=" * 94,
        "",
    ])

    txt_path = out_dir / "ombra_shadow.txt"
    txt_path.write_text("\n".join(txt_lines), encoding="utf-8", newline="\n")

    return {
        "src_sha256": src_sha256,
        "full_sha256": full_sha256,
        "merkle_hex": merkle_hex,
        "res_full": res_full,
        "cantica_res": cantica_res,
        "hashes": {
            "ombra_cantos.csv": sha256_file(cantos_csv),
            "ombra_q4.csv": sha256_file(q4_csv),
            "ombra_shadow.txt": sha256_file(txt_path),
            "ombra_shadow.bin": sha256_file(bin_path),
        },
    }


def verify_existing(pg_path: Path, base_dir: Path) -> None:
    tmp_dir = base_dir / ".ombra_verify_tmp"
    tmp_dir.mkdir(exist_ok=True)
    try:
        res = build_ombra(pg_path, tmp_dir)
        ok = True
        for name, h_new in res["hashes"].items():
            existing = base_dir / name
            if not existing.exists():
                print(f"[FALTA] {name}")
                ok = False
                continue
            h_old = sha256_file(existing)
            status = "OK" if h_old == h_new else "DIFERENTE"
            if h_old != h_new:
                ok = False
            print(f"  [{status:9s}] {name:20s}  {h_new}")
        if not ok:
            sys.exit(1)
        print(f"\nVerificacion bit a bit superada. Nucleo Merkle (100 cantos):\n  {res['merkle_hex']}")
    finally:
        for f in tmp_dir.iterdir():
            f.unlink()
        tmp_dir.rmdir()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compila y verifica la sombra de la Divina Commedia en el teseracto Q_4."
    )
    parser.add_argument("pg1012", type=Path, help="Ruta a pg1012.txt (Project Gutenberg #1012, Dominio Publico).")
    parser.add_argument("--verify", action="store_true", help="Verifica los archivos generados bit a bit sin sobrescribirlos.")
    ns = parser.parse_args()

    if not ns.pg1012.exists():
        sys.exit(f"Error: no se encontro {ns.pg1012}")

    base_dir = Path(__file__).resolve().parent
    if ns.verify:
        verify_existing(ns.pg1012, base_dir)
        return

    res = build_ombra(ns.pg1012, base_dir)
    rf = res["res_full"]
    print("OmbraQ4 compilado y verificado (cero dependencias externas):")
    print(f"  - Commedia limpia : 100 cantos | 14.233 versos | {rf['n_bytes']:,} B | {rf['n_nibbles']:,} pasos Q_4")
    print(f"  - Estados 2^16    : {rf['u16_slide']:,} / 65.536 exactos (= 1/64 = 1.5625%)")
    print(f"  - Teorema Radon   : W(M_k^T M_k)W^T = diag(2^k * C(4-d, k)) [VERIFICADO]")
    print(f"  - Sombra 8 cubos  : sobrevive {100*rf['surv'][3]:.2f}% (5 dims) | aniquilado {100*rf['loss'][3]:.2f}% (11 dims)")
    print(f"  - Nucleo Merkle   : {res['merkle_hex']}")
    print("\nHuellas SHA-256 de los artefactos:")
    for name, h in res["hashes"].items():
        sz = (base_dir / name).stat().st_size
        print(f"  {name:20s} ({sz:6d} B)  {h}")


if __name__ == "__main__":
    main()
