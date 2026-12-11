import itertools
import sympy as sp

A = sp.symbols('A')
d = -A**2 - A**-2


# ---------------------------------------------------------------------------
# ESERCIZIO: il bracket di Kauffman (somma sugli stati)
# ---------------------------------------------------------------------------

def kauffman_bracket(pd):
    """pd: lista di tuple (a, b, c, d). Restituisce <D> come espressione in A."""
    total = 0
    for state in itertools.product([0, 1], repeat=len(pd)):   # 0 = smoothing A, 1 = smoothing B
        pairs = []          # i collegamenti tra tratti in questo stato
        nA, nB = 0, 0       # quanti smoothing A e quanti B
        for (a, b, c, dd), s in zip(pd, state):   # dd e non d: d e' gia' il valore del cerchio
            if s == 0:
                # TODO (1): smoothing A -> aggiungi a pairs le coppie (a, b) e (c, dd); aumenta nA
                pass
            else:
                # TODO (2): smoothing B -> aggiungi a pairs le coppie (a, dd) e (b, c); aumenta nB
                pass
        # TODO (3): aggiungi a total il peso dello stato: A**(nA - nB) * d**count_loops(pairs)
    return sp.factor(sp.expand(total))


# ---------------------------------------------------------------------------
# STRUMENTI GIÀ PRONTI (non fanno parte dell'esercizio)
# ---------------------------------------------------------------------------

def count_loops(pairs):
    """Conta i cerchi di uno stato, con il metodo "a colori".
    pairs: lista di coppie (i, j) = 'il tratto i è collegato al tratto j'.
    Ogni tratto parte con un colore suo; quando due tratti sono collegati,
    tutto il gruppo del secondo viene ridipinto col colore del primo.
    Alla fine: numero di colori diversi = numero di cerchi."""
    color = {}
    for i, j in pairs:
        color.setdefault(i, i)
        color.setdefault(j, j)
        ci, cj = color[i], color[j]
        if ci != cj:
            for x in color:
                if color[x] == cj:
                    color[x] = ci
    return len(set(color.values()))


def braid_closure(n, word):
    """Costruisce il diagramma chiudendo una treccia (Lezione 1, passo 6).

    n    : numero di fili
    word : lista di interi; +i = sigma_i (il filo i incrocia il filo i+1),
           -i = sigma_i^{-1} (incrocio opposto).  Esempio: [1, 1, 1] = sigma_1^3 = trifoglio.

    Restituisce (pd, segni, coppie):
      pd     : lista di incroci (a, b, c, d) nella convenzione PD
      segni  : segno (+1 / -1) di ogni incrocio, quello di slide 17
      coppie : per ogni incrocio, (anello del primo filo, anello del secondo filo);
               serve per il linking number (incroci misti = anelli diversi)."""
    lab = list(range(n))      # etichetta del tratto attualmente in ogni posizione
    nxt = n
    pd, segni, fili = [], [], []
    for g in word:
        i = abs(g) - 1
        L, R = lab[i], lab[i + 1]          # tratti in arrivo (sinistra, destra)
        Lp, Rp = nxt, nxt + 1              # tratti in uscita (sinistra, destra)
        nxt += 2
        if g > 0:
            pd.append((R, Rp, Lp, L)); segni.append(+1)
        else:
            pd.append((L, R, Rp, Lp)); segni.append(-1)
        fili.append((L, R))
        lab[i], lab[i + 1] = Lp, Rp
    # chiusura: il tratto in uscita in cima si collega a quello di partenza in fondo
    chiudi = {lab[j]: j for j in range(n)}
    pd = [tuple(chiudi.get(x, x) for x in X) for X in pd]
    fili = [(chiudi.get(a, a), chiudi.get(b, b)) for a, b in fili]
    # anelli: due tratti stanno nello stesso anello se uno continua nell'altro
    collegamenti = []
    for (a, b, c, dd), s in zip(pd, segni):
        if s > 0:   # (R, Rp, Lp, L): R continua in Lp, L continua in Rp
            collegamenti += [(a, c), (dd, b)]
        else:       # (L, R, Rp, Lp): L continua in Rp, R continua in Lp
            collegamenti += [(a, c), (b, dd)]
    color = {}
    for i, j in collegamenti:
        color.setdefault(i, i); color.setdefault(j, j)
        ci, cj = color[i], color[j]
        if ci != cj:
            for x in color:
                if color[x] == cj:
                    color[x] = ci
    nomi = {c: k for k, c in enumerate(sorted(set(color.values())))}
    coppie = [(nomi[color[a]], nomi[color[b]]) for a, b in fili]
    return pd, segni, coppie
