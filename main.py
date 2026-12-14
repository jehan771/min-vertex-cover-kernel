import os

BITS = [1 << i for i in range(40)]


def components_deg(adj, alive):
    """Connected components of the subgraph induced by `alive` (bitmask).

    Returns a list of (component_mask, degree_sum).  A vertex has no
    neighbours outside its component, so the degree sum taken over the
    full adjacency masks is exact for the component.
    """
    comps = []
    while alive:
        seed = alive & -alive
        comp = seed
        frontier = seed
        degsum = 0
        while frontier:
            nb = 0
            m = frontier
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                nb |= adj[v]
                degsum += adj[v].bit_count()
            frontier = nb & alive & ~comp
            comp |= frontier
        comps.append((comp, degsum))
        alive &= ~comp
    return comps


def kernel_reduce(adj, alive):
    """Take isolated vertices and leaves into a maximum independent set.

    A leaf can always be swapped into some maximum independent set, so
    taking it (and dropping its only neighbour) is safe.  Returns the
    remaining mask and how many vertices were taken.
    """
    taken = 0
    while alive:
        progressed = False
        m = alive
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            if not alive & b:
                continue
            nb = adj[v] & alive
            d = nb.bit_count()
            if d == 0:
                alive ^= b
                taken += 1
                progressed = True
            elif d == 1:
                alive &= ~(nb | b)
                taken += 1
                progressed = True
        if not progressed:
            break
    return alive, taken


def bipartite_vc(adj, comp):
    """Minimum vertex cover size if the component is bipartite, else None.

    By Koenig's theorem the answer equals the maximum matching size,
    found here with Kuhn's augmenting-path algorithm (n <= 40).
    """
    seed = comp & -comp
    left = seed
    seen = seed
    frontier = seed
    side = 1
    while frontier:
        nb = 0
        m = frontier
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            nb |= adj[v]
        nb &= comp
        if nb & (left if side == 1 else seen & ~left):
            return None
        new = nb & ~seen
        if side == 2:
            left |= new
        seen |= new
        frontier = new
        side = 3 - side
    match_r = {}

    def try_k(u, seen_v):
        m = adj[u] & comp
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            if v in seen_v:
                continue
            seen_v.add(v)
            if v not in match_r or try_k(match_r[v], seen_v):
                match_r[v] = u
                return True
        return False

    lv = []
    m = left
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        lv.append(((adj[v] & comp).bit_count(), v))
    lv.sort()
    matching = 0
    for _, u in lv:
        if try_k(u, set()):
            matching += 1
    return matching


def greedy_alpha(adj, alive):
    """Greedy maximum-independent-set lower bound (min degree first)."""
    cnt = 0
    while alive:
        bv = -1
        bd = 99
        m = alive
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            d = (adj[v] & alive).bit_count()
            if d < bd:
                bd = d
                bv = v
        cnt += 1
        alive &= ~(adj[bv] | (1 << bv))
    return cnt


def relabel_degree(adj, alive):
    """Relabel vertices by ascending degree when that is likely to help.

    The branch-and-bound below colours the complement graph picking the
    lowest set bit first, so giving low-degree vertices small indices
    makes the greedy colouring (and its bound) stronger on irregular
    sparse/medium graphs.  Dense graphs and regular graphs are left
    alone: there the relabelling cost outweighs any gain.
    """
    vs = []
    m = alive
    degsum = 0
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        d = (adj[v] & alive).bit_count()
        degsum += d
        vs.append((d, v))
    k = len(vs)
    if degsum > 12 * k:
        return adj, alive
    vs.sort()
    if vs[0][0] == vs[-1][0]:
        return adj, alive
    pos = [0] * 64
    for i, (_, v) in enumerate(vs):
        pos[v] = i
    nadj = [0] * k
    for i, (_, v) in enumerate(vs):
        mm = adj[v] & alive
        nm = 0
        while mm:
            b = mm & -mm
            w = b.bit_length() - 1
            mm ^= b
            nm |= 1 << pos[w]
        nadj[i] = nm
    return nadj, (1 << k) - 1


def tomita_alpha(adj, alive, lb):
    """Exact independence number: Tomita max-clique search on the complement.

    Bitmask branch and bound with a greedy-colouring bound.  `keep[v]`
    is the set a colour class may still grow into after taking v (the
    neighbours of v in the original graph), which makes the colouring
    loop a single AND per vertex.
    """
    comp = [0] * 64
    keep = [0] * 64
    nalive = ~alive
    m = alive
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        comp[v] = alive ^ adj[v] ^ b
        keep[v] = adj[v] | nalive
    best = lb

    def expand(depth, P):
        nonlocal best
        verts = []
        colors = []
        va = verts.append
        ca = colors.append
        color = 0
        Q = P
        while Q:
            color += 1
            C = Q
            while C:
                b = C & -C
                v = b.bit_length() - 1
                va(v)
                ca(color)
                Q ^= b
                C &= keep[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            newP = P & comp[v]
            if newP:
                expand(depth + 1, newP)
            elif depth + 1 > best:
                best = depth + 1
            P ^= 1 << v

    expand(0, alive)
    return best


def solve_graph(n, adj):
    if n == 0:
        return 0
    total = 0
    for comp, degsum in components_deg(adj, (1 << n) - 1):
        cn = comp.bit_count()
        if cn <= 2:
            total += 1 if cn == 2 else 0
            continue
        if degsum <= 8 * cn:
            bv = bipartite_vc(adj, comp)
            if bv is not None:
                total += bv
                continue
        if degsum <= 7 * cn:
            alive, taken = kernel_reduce(adj, comp)
        else:
            alive, taken = comp, 0
        if not alive:
            total += cn - taken
            continue
        alpha = taken
        for s, _ in components_deg(adj, alive):
            lb = greedy_alpha(adj, s)
            nadj, nalive = relabel_degree(adj, s)
            alpha += tomita_alpha(nadj, nalive, lb)
        total += cn - alpha
    return total


def main():
    names = os.listdir("/input")
    name = names[0]
    for cand in names:
        if cand.endswith(".in"):
            name = cand
            break
    with open("/input/" + name, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    i = 1
    out = []
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for u, v in zip(nums[i:i + 2 * m:2], nums[i + 1:i + 2 * m:2]):
            adj[u] |= BITS[v]
            adj[v] |= BITS[u]
        i += 2 * m
        out.append(str(solve_graph(n, adj)))
    stem = name[:-3] if name.endswith(".in") else name
    with open("/output/" + stem + ".out", "w") as f:
        f.write("\n".join(out) + "\n")


main()
