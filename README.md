# alc-ime-26-hylbert

Repositório da disciplina **Álgebra Linear Computacional** — Mestrado em Engenharia de Defesa, Instituto Militar de Engenharia (IME), 2026.2.

## Conteúdo

### Provas

| Prova | Questão | Arquivo | Descrição |
|-------|---------|---------|-----------|
| P1 | Q5 | [`alc-p1-Q5-hylbert.py`](alc-p1-Q5-hylbert.py) · [vídeo](alc-p1-Q5-hylbert.mp4) | `resolve_lu(A, b)`: resolve `Ax = b` por decomposição LU sem pivoteamento |
| P2 | Q5 | [`alc26-p2q5-hylbert.py`](alc26-p2q5-hylbert.py) | `imagem_espelhada(v, a, b)`: reflexão de um vetor n-dimensional no plano gerado por `a` e `b` |

### Listas de exercícios

| Lista | Arquivo | Assuntos |
|-------|---------|----------|
| 1 | [`alc-ime-26-2-lista1-hylbert.pdf`](listas/alc-ime-26-2-lista1-hylbert.pdf) | Matriz inversa, subespaços, transformações lineares, substituição regressiva |
| 2 | [`alc-ime-26-2-lista2-hylbert.pdf`](listas/alc-ime-26-2-lista2-hylbert.pdf) | Subespaços, mudança de base, posto e norma, matrizes ortogonais |
| 3 | [`alc-ime-26-2-lista3-hylbert.pdf`](listas/alc-ime-26-2-lista3-hylbert.pdf) | Contagem de flops, normas e número de condição |
| 4 | [`alc-ime-26-2-lista4-hylbert.pdf`](listas/alc-ime-26-2-lista4-hylbert.pdf) | Fatoração LU, eliminação de Gauss com pivoteamento parcial, Gram-Schmidt e QR |

## Como executar

Os códigos usam Python 3 e NumPy:

```bash
pip install numpy
python3 alc26-p2q5-hylbert.py
```

Cada arquivo roda um exemplo quando executado diretamente.
