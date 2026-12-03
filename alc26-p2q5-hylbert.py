"""
Prova 2 - Algebra Linear Computacional (2026.2) - Questao 5
Aluno: Hylbert Bentes Rocha Rodrigues

Imagem espelhada de um vetor v (n dimensoes) em relacao a um "espelho"
situado no plano gerado por dois vetores a e b (plano que contem a origem).

Se p e a projecao ortogonal de v sobre o plano span{a, b}, entao
v = p + (v - p), com (v - p) perpendicular ao espelho. A reflexao mantem
a parte no plano e inverte a parte perpendicular:

    v' = p - (v - p) = 2p - v
"""
import numpy as np

# Tolerancia relativa (seno do angulo minimo) para independencia linear
TOL = 1e-12


def _como_vetor(x, nome):
    """Converte x (lista, vetor (n,) ou vetor coluna (n, 1)) para vetor (n,)."""
    x = np.array(x, dtype=float)
    if x.ndim == 2 and x.shape[1] == 1:
        x = x[:, 0]
    if x.ndim != 1:
        raise ValueError(f"{nome} deve ser um vetor (n,) ou coluna (n, 1).")
    return x


def base_ortonormal(a, b):
    """Gram-Schmidt com reortogonalizacao: base ortonormal {q1, q2} de span{a, b}.

    Retorna ValueError se a e b forem nulos ou linearmente dependentes,
    pois nesse caso nao definem um plano (subespaco de dimensao 2).
    """
    base = []
    for w in (a, b):
        norma_w = np.linalg.norm(w)
        if norma_w <= np.finfo(float).tiny:
            raise ValueError(
                "Os vetores a e b devem ser nao nulos e linearmente "
                "independentes para gerar um plano."
            )

        # Normaliza antes para manter o criterio independente de escala
        u = w / norma_w

        # Dois passos (reortogonalizacao) preservam a ortogonalidade mesmo
        # quando a e b sao quase colineares
        for _ in range(2):
            for q in base:
                u = u - (q @ u) * q

        norma_u = np.linalg.norm(u)
        if norma_u <= TOL:
            raise ValueError(
                "Os vetores a e b sao linearmente dependentes e nao geram "
                "um plano."
            )
        base.append(u / norma_u)
    return base


def imagem_espelhada(v, a, b):
    """Retorna a imagem de v refletida no plano gerado por a e b.

    v, a, b: vetores coluna de n dimensoes (tambem aceita listas e (n,)).
    Retorno: v' = 2*proj(v) - v, com o mesmo formato de v
    (vetor coluna (n, 1) se v for coluna).
    """
    formato = np.shape(v)
    v = _como_vetor(v, "v")
    a = _como_vetor(a, "a")
    b = _como_vetor(b, "b")

    n = v.shape[0]
    if a.shape[0] != n or b.shape[0] != n:
        raise ValueError("v, a e b devem ter a mesma dimensao n.")

    # Projecao ortogonal de v sobre o plano: p = sum (q . v) q
    p = np.zeros(n)
    for q in base_ortonormal(a, b):
        p = p + (q @ v) * q

    v_linha = 2.0 * p - v

    if len(formato) == 2:
        return v_linha.reshape(formato)
    return v_linha


if __name__ == "__main__":
    # Exemplo 3D: espelho no plano xy (gerado por e1 e e2)
    v = np.array([[1.0], [2.0], [3.0]])
    a = np.array([[1.0], [0.0], [0.0]])
    b = np.array([[0.0], [1.0], [0.0]])
    print("v' =\n", imagem_espelhada(v, a, b))   # esperado [1, 2, -3]

    # Exemplo 4D com vetores nao ortogonais
    v = np.array([[1.0], [2.0], [3.0], [4.0]])
    a = np.array([[1.0], [1.0], [0.0], [0.0]])
    b = np.array([[1.0], [0.0], [1.0], [1.0]])
    print("v' =\n", imagem_espelhada(v, a, b))
