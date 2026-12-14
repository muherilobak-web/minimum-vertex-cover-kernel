import os

_BIT = tuple(1 << i for i in range(40))


def _expand(cand, cur, adj, nonadj, best):
    # Maximum independent set branch and bound on the candidate bitmask.
    # Colouring the complement graph partitions candidates into cliques of
    # this graph; the colour number of a vertex bounds how many more
    # independent vertices can still be taken from its prefix.
    if cur + cand.bit_count() <= best:
        return best
    # A -1 sentinel in the order list marks the start of each colour
    # class, so scanning it backwards knows the bound for every vertex.
    order = []
    append = order.append
    uncoloured = cand
    colour = 0
    while uncoloured:
        colour += 1
        append(-1)
        avail = uncoloured
        while avail:
            low = avail & -avail
            v = low.bit_length() - 1
            append(v)
            uncoloured ^= low
            avail &= adj[v]
    if cur + colour <= best:
        return best
    for v in reversed(order):
        if v < 0:
            colour -= 1
            if cur + colour <= best:
                return best
            continue
        rest = cand & nonadj[v]
        if rest:
            best = _expand(rest, cur + 1, adj, nonadj, best)
        elif cur + 1 > best:
            best = cur + 1
        cand ^= 1 << v
    return best


def _expand_lowdeg(cand, cur, adj, nonadj, best):
    # Same search, but first take every vertex of degree at most one in the
    # candidate set: such a vertex can always join the independent set.
    # Worth its scan only on subcubic components, where branching keeps
    # creating leaves.
    while True:
        rest = cand
        found = -1
        found_nbrs = 0
        while rest:
            low = rest & -rest
            v = low.bit_length() - 1
            rest ^= low
            nbrs = adj[v] & cand
            if not nbrs or not nbrs & (nbrs - 1):
                found = v
                found_nbrs = nbrs
                break
        if found < 0:
            break
        cur += 1
        cand &= ~(found_nbrs | (1 << found))
        if not cand:
            return best if best > cur else cur
    order = []
    append = order.append
    uncoloured = cand
    colour = 0
    while uncoloured:
        colour += 1
        append(-1)
        avail = uncoloured
        while avail:
            low = avail & -avail
            v = low.bit_length() - 1
            append(v)
            uncoloured ^= low
            avail &= adj[v]
    if cur + colour <= best:
        return best
    for v in reversed(order):
        if v < 0:
            colour -= 1
            if cur + colour <= best:
                return best
            continue
        rest = cand & nonadj[v]
        if rest:
            best = _expand_lowdeg(rest, cur + 1, adj, nonadj, best)
        elif cur + 1 > best:
            best = cur + 1
        cand ^= 1 << v
    return best


def _alpha(comp, adj, n, deg, verts, queue, min_deg, max_deg):
    # Size of a maximum independent set inside one connected component.
    # The caller collected degrees, the vertex list and the leaves while
    # flooding the component, so they are not scanned for again here.
    bit = _BIT
    alive = comp
    taken = 0
    # A leaf can always join the independent set, which excludes its only
    # neighbour; an isolated vertex can always join too.
    while queue:
        v = queue.pop()
        vbit = bit[v]
        if not alive & vbit:
            continue
        nbrs = adj[v] & alive
        if not nbrs:
            taken += 1
            alive ^= vbit
        elif not nbrs & (nbrs - 1):
            u = nbrs.bit_length() - 1
            taken += 1
            alive &= ~(vbit | bit[u])
            affected = adj[u] & alive
            while affected:
                low = affected & -affected
                w = low.bit_length() - 1
                d = deg[w] - 1
                deg[w] = d
                if d <= 1:
                    queue.append(w)
                affected ^= low
    if not alive:
        return taken
    if alive != comp:
        verts = [v for v in verts if alive & bit[v]]
    # Greedy independent set in increasing degree order as a first bound.
    # A regular component is already in a valid order for that.
    if min_deg < max_deg:
        verts.sort(key=deg.__getitem__)
    blocked = 0
    greedy = 0
    for v in verts:
        if not blocked & bit[v]:
            greedy += 1
            blocked |= adj[v] | bit[v]
    if min_deg == max_deg and 4 <= max_deg <= 7 and len(verts) >= 30:
        # On a regular component the static order is arbitrary and its
        # greedy set is usually well short of optimal; a dynamic
        # minimum-degree greedy set is much closer and prunes the search
        # by more than its scan costs.  Elsewhere it does not pay.
        rest = alive
        dynamic = 0
        while rest:
            scan = rest
            pick = -1
            pick_deg = 99
            while scan:
                low = scan & -scan
                v = low.bit_length() - 1
                scan ^= low
                d = (adj[v] & rest).bit_count()
                if d < pick_deg:
                    pick_deg = d
                    pick = v
            dynamic += 1
            rest &= ~(adj[pick] | bit[pick])
        if dynamic > greedy:
            greedy = dynamic
    nonadj = [0] * n
    for v in verts:
        nonadj[v] = (alive & ~adj[v]) ^ bit[v]
    if max_deg <= 3:
        return _expand_lowdeg(alive, taken, adj, nonadj, taken + greedy)
    return _expand(alive, taken, adj, nonadj, taken + greedy)


def _cover(adj, n):
    bit = _BIT
    remaining = 0
    for i in range(n):
        if adj[i]:
            remaining |= bit[i]
    deg = [0] * n
    cover = 0
    while remaining:
        low = remaining & -remaining
        comp = low
        frontier = low
        verts = []
        queue = []
        min_deg = 99
        max_deg = 0
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                flow = f & -f
                v = flow.bit_length() - 1
                f ^= flow
                nbrs |= adj[v]
                d = adj[v].bit_count()
                deg[v] = d
                verts.append(v)
                if d < min_deg:
                    min_deg = d
                if d > max_deg:
                    max_deg = d
                if d <= 1:
                    queue.append(v)
            frontier = nbrs & remaining & ~comp
            comp |= frontier
        remaining ^= comp
        alpha = _alpha(comp, adj, n, deg, verts, queue, min_deg, max_deg)
        cover += comp.bit_count() - alpha
    return cover


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = ""
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    bit = _BIT
    answers = []
    pos = 1
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        for u, v in zip(nums[pos:end:2], nums[pos + 1:end:2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        pos = end
        answers.append(str(_cover(adj, n)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    text = "\n".join(answers) + "\n"
    try:
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)
    except FileNotFoundError:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, out_name), "w") as fh:
            fh.write(text)


main()
