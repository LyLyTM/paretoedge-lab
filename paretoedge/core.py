"""Mặt Pareto của tô màu cạnh đa mục tiêu: census chính xác, điểm phi lồi,
tìm kiếm Kempe, thư giãn LP phân số kèm chứng chỉ đối ngẫu kiểm tra bằng
số hữu tỉ chính xác, và branch-and-bound epsilon-constraint.

Định nghĩa của lab (abstract bài gốc không nêu hàm mục tiêu cụ thể):
một tô màu cạnh hợp lệ dùng bảng màu 0..K-1; mỗi màu c có cặp chi phí
(a_c, b_c) không âm (ví dụ giá và độ trễ của kênh). Hai mục tiêu cần
cực tiểu hoá là tổng chi phí a và tổng chi phí b trên mọi cạnh.
Hai mô hình phụ: (makespan, tổng có trọng số sum w_e*color(e)) và
(makespan, tải trọng số lớn nhất của một lớp màu).
"""
from fractions import Fraction
import random


# ---------- đồ thị ----------
def path_graph(n):
    return n, [(i, i + 1) for i in range(n - 1)]


def cycle_graph(n):
    return n, [(i, (i + 1) % n) for i in range(n)]


def star_graph(n):
    return n, [(0, i) for i in range(1, n)]


def complete_graph(n):
    return n, [(i, j) for i in range(n) for j in range(i + 1, n)]


def complete_bipartite(a, b):
    return a + b, [(i, a + j) for i in range(a) for j in range(b)]


def petersen_graph():
    edges = [(i, (i + 1) % 5) for i in range(5)]
    edges += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    edges += [(i, 5 + i) for i in range(5)]
    return 10, edges


def grid_graph(rows, cols):
    def vid(r, c):
        return r * cols + c
    edges = []
    for r in range(rows):
        for c in range(cols):
            if r + 1 < rows:
                edges.append((vid(r, c), vid(r + 1, c)))
            if c + 1 < cols:
                edges.append((vid(r, c), vid(r, c + 1)))
    return rows * cols, edges


def random_graph(n, p, seed):
    rng = random.Random(seed)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)
             if rng.random() < p]
    return n, edges


def max_degree(n, edges):
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    return max(deg) if deg else 0


def edge_adjacency(edges):
    m = len(edges)
    adj = [[] for _ in range(m)]
    for i, (u, v) in enumerate(edges):
        for j in range(i + 1, m):
            a, b = edges[j]
            if u in (a, b) or v in (a, b):
                adj[i].append(j)
                adj[j].append(i)
    return adj


def is_proper(edges, coloring):
    for i, (u, v) in enumerate(edges):
        for j in range(i + 1, len(edges)):
            a, b = edges[j]
            if (u in (a, b) or v in (a, b)) and coloring[i] == coloring[j]:
                return False
    return True


# ---------- census tô màu ----------
def all_colorings(n, edges, palette):
    """Mọi tô màu cạnh hợp lệ với màu 0..palette-1 (backtracking)."""
    m = len(edges)
    adj = edge_adjacency(edges)
    order = sorted(range(m), key=lambda i: -len(adj[i]))
    col = [-1] * m
    out = []

    def rec(t):
        if t == m:
            out.append(tuple(col))
            return
        i = order[t]
        used = {col[j] for j in adj[i] if col[j] >= 0}
        for c in range(palette):
            if c not in used:
                col[i] = c
                rec(t + 1)
                col[i] = -1

    rec(0)
    return out


def greedy_coloring(n, edges, palette, costs, lam=Fraction(1, 2), order=None):
    """Tô tham lam theo thứ tự cạnh cho trước, chọn màu khả thi rẻ nhất
    theo lam*a + (1-lam)*b. Trả None nếu kẹt (không còn màu)."""
    m = len(edges)
    adj = edge_adjacency(edges)
    if order is None:
        order = list(range(m))
    col = [-1] * m
    for i in order:
        used = {col[j] for j in adj[i] if col[j] >= 0}
        cand = [c for c in range(palette) if c not in used]
        if not cand:
            return None
        col[i] = min(cand, key=lambda c: lam * costs[c][0]
                     + (1 - lam) * costs[c][1])
    return tuple(col)


# ---------- mục tiêu ----------
def cost_point(coloring, costs):
    return (sum(costs[c][0] for c in coloring),
            sum(costs[c][1] for c in coloring))


def makespan_weighted_point(coloring, weights):
    if not coloring:
        return (0, 0)
    return (max(coloring) + 1,
            sum(w * c for w, c in zip(weights, coloring)))


def makespan_maxload_point(coloring, weights):
    if not coloring:
        return (0, 0)
    k = max(coloring) + 1
    loads = [0] * k
    for w, c in zip(weights, coloring):
        loads[c] += w
    return (k, max(loads))


# ---------- mặt Pareto ----------
def pareto_front(points):
    """Điểm không bị trội (cực tiểu hoá cả hai), sắp theo x tăng, y giảm."""
    out = []
    best_y = None
    for x, y in sorted(set(points)):
        if best_y is None or y < best_y:
            out.append((x, y))
            best_y = y
    return out


def front_with_witnesses(colorings, point_fn):
    best = {}
    for col in colorings:
        p = point_fn(col)
        if p not in best:
            best[p] = col
    front = pareto_front(best.keys())
    return front, {p: best[p] for p in front}


def supported_points(front):
    """Điểm Pareto được weighted-sum tìm thấy: nằm trên bao lồi dưới.
    Kiểm tra chính xác bằng số nguyên (nhân chéo), không dùng float."""
    sup = []
    for p in front:
        ok = True
        for a in front:
            for b in front:
                if a[0] < p[0] < b[0]:
                    # p.y > nội suy tuyến tính a-b tại p.x  <=>  phi lồi
                    lhs = (p[1] - a[1]) * (b[0] - a[0])
                    rhs = (b[1] - a[1]) * (p[0] - a[0])
                    if lhs > rhs:
                        ok = False
        if ok:
            sup.append(p)
    return sup


def weighted_sum_best(points, lam):
    """Điểm tối ưu của lam*x + (1-lam)*y trên tập điểm (lam hữu tỉ)."""
    return min(points, key=lambda p: lam * p[0] + (1 - lam) * p[1])


def hypervolume(front, ref):
    """Diện tích bị trội bởi mặt (cực tiểu hoá) so với điểm tham chiếu ref
    lớn hơn mọi điểm của mặt theo từng tọa độ. Chính xác nguyên/hữu tỉ."""
    hv = Fraction(0)
    prev_x = None
    for x, y in sorted(front):
        if prev_x is not None:
            hv += (x - prev_x) * (ref[1] - prev_y)
        prev_x, prev_y = x, y
    if front:
        hv += (ref[0] - prev_x) * (ref[1] - prev_y)
    return hv


def epsilon_factor(approx_front, true_front):
    """epsilon nhỏ nhất sao cho mọi điểm thật p có điểm xấp xỉ q với
    q_i <= (1+epsilon) p_i cả hai tọa độ (p_i = 0 đòi q_i = 0).
    Trả Fraction, hoặc None nếu không tồn tại epsilon hữu hạn."""
    worst = Fraction(0)
    for p in true_front:
        best = None
        for q in approx_front:
            need = Fraction(0)
            feasible = True
            for qi, pi in zip(q, p):
                if pi == 0:
                    if qi > 0:
                        feasible = False
                        break
                else:
                    need = max(need, Fraction(qi, pi) - 1)
            if feasible and (best is None or need < best):
                best = need
        if best is None:
            return None
        worst = max(worst, best)
    return worst


# ---------- Kempe chain ----------
def kempe_neighbors(edges, coloring, palette):
    """Mọi tô màu kề qua một phép hoán đổi Kempe: chọn cặp màu (a,b),
    lấy một thành phần liên thông của đồ thị con gồm cạnh màu a/b
    (đỉnh là đầu mút), hoán đổi a<->b trên thành phần đó."""
    m = len(edges)
    out = set()
    for a in range(palette):
        for b in range(a + 1, palette):
            # thành phần liên thông theo đỉnh của các cạnh màu a hoặc b
            parent = {}

            def find(x):
                parent.setdefault(x, x)
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            comp_edges = {}
            for i, (u, v) in enumerate(edges):
                if coloring[i] in (a, b):
                    ru, rv = find(u), find(v)
                    if ru != rv:
                        parent[ru] = rv
            for i, (u, v) in enumerate(edges):
                if coloring[i] in (a, b):
                    comp_edges.setdefault(find(u), []).append(i)
            for idxs in comp_edges.values():
                new = list(coloring)
                for i in idxs:
                    new[i] = b if coloring[i] == a else a
                t = tuple(new)
                if t != coloring:
                    out.add(t)
    return out


def kempe_component(edges, start, palette, cap=200000):
    """BFS toàn bộ thành phần Kempe chứa start; trả (tập tô màu, khoảng
    cách từ start) hoặc (None, None) nếu vượt cap."""
    dist = {start: 0}
    frontier = [start]
    while frontier:
        nxt = []
        for col in frontier:
            for nb in kempe_neighbors(edges, col, palette):
                if nb not in dist:
                    dist[nb] = dist[col] + 1
                    nxt.append(nb)
                    if len(dist) > cap:
                        return None, None
        frontier = nxt
    return set(dist), dist


def kempe_pareto_search(edges, starts, palette, costs, max_rounds=50):
    """Tìm kiếm cục bộ Pareto kiểu Kempe: giữ kho lưu trữ không bị trội,
    mở rộng lân cận Kempe của mọi tô màu trong kho cho tới khi ổn định.
    Trả (mặt tìm được, số tô màu đã thăm)."""
    archive = {}  # điểm -> tô màu
    visited = set()
    frontier = []
    for s in starts:
        if s is not None and s not in visited:
            frontier.append(s)
    for _ in range(max_rounds):
        if not frontier:
            break
        nxt = []
        for col in frontier:
            if col in visited:
                continue
            visited.add(col)
            p = cost_point(col, costs)
            # chỉ giữ nếu không bị trội bởi kho hiện tại
            if any(q[0] <= p[0] and q[1] <= p[1] for q in archive):
                continue
            archive = {q: c for q, c in archive.items()
                       if not (p[0] <= q[0] and p[1] <= q[1])}
            archive[p] = col
            for nb in kempe_neighbors(edges, col, palette):
                if nb not in visited:
                    nxt.append(nb)
        frontier = nxt
    return pareto_front(archive.keys()), len(visited)


# ---------- LP phân số + chứng chỉ đối ngẫu ----------
def _simplex_max(c, A, b):
    """max c.x  s.t. A x <= b, x >= 0, b >= 0. Simplex tableau quy tắc
    Bland, số hữu tỉ chính xác. Trả (giá trị tối ưu, x, giá bóng của
    các ràng buộc) hoặc None nếu không bị chặn."""
    n = len(c)
    m = len(A)
    # tableau: m hàng ràng buộc + 1 hàng mục tiêu; cột: n biến + m slack + RHS
    T = []
    for i in range(m):
        row = [Fraction(A[i][j]) for j in range(n)]
        row += [Fraction(1) if k == i else Fraction(0) for k in range(m)]
        row.append(Fraction(b[i]))
        T.append(row)
    obj = [Fraction(-c[j]) for j in range(n)] + [Fraction(0)] * m + [Fraction(0)]
    T.append(obj)
    basis = [n + i for i in range(m)]
    width = n + m + 1
    while True:
        # Bland: cột vào nhỏ nhất có hệ số âm ở hàng mục tiêu
        enter = None
        for j in range(n + m):
            if T[m][j] < 0:
                enter = j
                break
        if enter is None:
            break
        # tỉ lệ tối thiểu, hòa thì biến cơ sở nhỏ nhất (Bland)
        leave = None
        best_ratio = None
        for i in range(m):
            if T[i][enter] > 0:
                ratio = T[i][width - 1] / T[i][enter]
                if (best_ratio is None or ratio < best_ratio
                        or (ratio == best_ratio and basis[i] < basis[leave])):
                    best_ratio = ratio
                    leave = i
        if leave is None:
            return None
        piv = T[leave][enter]
        T[leave] = [v / piv for v in T[leave]]
        for i in range(m + 1):
            if i != leave and T[i][enter] != 0:
                factor = T[i][enter]
                T[i] = [v - factor * w for v, w in zip(T[i], T[leave])]
        basis[leave] = enter
    x = [Fraction(0)] * n
    for i in range(m):
        if basis[i] < n:
            x[basis[i]] = T[i][width - 1]
    shadow = [T[m][n + i] for i in range(m)]
    return T[m][width - 1], x, shadow


def fractional_lp(n, edges, palette, costs, lam):
    """Thư giãn phân số của bài toán scalar hoá lam*a + (1-lam)*b:
    biến x_{e,c} >= 0, mỗi cạnh tổng theo màu = 1, mỗi đỉnh-màu tổng
    cạnh kề <= 1. Giải qua bài toán đối ngẫu bằng simplex chính xác;
    trả (giá trị LP, x dạng dict (e,c)->Fraction, chứng chỉ đối ngẫu
    (u_e, s_{v,c})). Checker độc lập ở verify_lp_certificate."""
    m = len(edges)
    scalar = [lam * costs[c][0] + (1 - lam) * costs[c][1]
              for c in range(palette)]
    # Đối ngẫu: max sum_e u_e - sum_{v,c} s_{v,c}
    #   s.t. u_e - s_{u,c} - s_{v,c} <= scalar_c  cho mỗi cạnh e=(u,v), màu c
    #   s >= 0, u tự do -> u = u+ - u-
    # Biến: [u+ (m), u- (m), s (n*palette)]
    nv = 2 * m + n * palette
    cvec = [Fraction(0)] * nv
    for e in range(m):
        cvec[e] = 1
        cvec[m + e] = -1
    for k in range(n * palette):
        cvec[2 * m + k] = -1
    A = []
    b = []
    for e, (u, v) in enumerate(edges):
        for col in range(palette):
            row = [Fraction(0)] * nv
            row[e] = 1
            row[m + e] = -1
            row[2 * m + u * palette + col] = -1
            row[2 * m + v * palette + col] = -1
            A.append(row)
            b.append(scalar[col])
    res = _simplex_max(cvec, A, b)
    if res is None:
        return None
    value, sol, shadow = res
    u_of = [sol[e] - sol[m + e] for e in range(m)]
    s_of = {(v, col): sol[2 * m + v * palette + col]
            for v in range(n) for col in range(palette)}
    # nghiệm nguyên thủy x_{e,c} = giá bóng của ràng buộc (e,c)
    x = {}
    for e in range(m):
        for col in range(palette):
            val = shadow[e * palette + col]
            if val:
                x[(e, col)] = val
    return value, x, (u_of, s_of)


def verify_lp_certificate(n, edges, palette, costs, lam, value, x, cert):
    """Checker độc lập, chỉ số hữu tỉ: x khả thi nguyên thủy, (u,s) khả
    thi đối ngẫu, và hai giá trị mục tiêu bằng nhau => tối ưu LP."""
    u_of, s_of = cert
    scalar = [lam * costs[c][0] + (1 - lam) * costs[c][1]
              for c in range(palette)]
    # nguyên thủy
    for (e, col), val in x.items():
        if val < 0:
            return False
    for e in range(len(edges)):
        if sum(x.get((e, c), Fraction(0)) for c in range(palette)) != 1:
            return False
    for v in range(n):
        for col in range(palette):
            tot = sum(x.get((e, col), Fraction(0))
                      for e, (a, b) in enumerate(edges) if a == v or b == v)
            if tot > 1:
                return False
    primal = sum(scalar[col] * val for (e, col), val in x.items())
    # đối ngẫu
    if any(val < 0 for val in s_of.values()):
        return False
    for e, (u, v) in enumerate(edges):
        for col in range(palette):
            if u_of[e] - s_of[(u, col)] - s_of[(v, col)] > scalar[col]:
                return False
    dual = sum(u_of) - sum(s_of.values())
    return primal == dual == value


# ---------- branch and bound epsilon-constraint ----------
def bnb_epsilon(n, edges, palette, costs, a_bound):
    """Cực tiểu hoá tổng b với ràng buộc tổng a <= a_bound bằng B&B.
    Cận dưới gồm hai lớp: (1) mỗi cạnh chưa gán lấy chi phí khả thi nhỏ
    nhất xét màu bị cấm bởi hàng xóm đã gán; (2) cận clique đỉnh: các
    cạnh chưa gán kề một đỉnh phải nhận màu phân biệt và tránh màu đã
    dùng tại đỉnh đó, nên tổng chi phí của chúng ít nhất bằng tổng các
    chi phí màu khả thi nhỏ nhất tương ứng. Lấy max hai lớp.
    Trả (điểm tốt nhất hoặc None, tô màu, số nút, nhật ký lá chứng minh)."""
    m = len(edges)
    adj = edge_adjacency(edges)
    incident = [[i for i, (u, v) in enumerate(edges) if u == x or v == x]
                for x in range(n)]
    col = [-1] * m
    best = [None, None]
    nodes = [0]
    proof = []

    def feasible(i):
        used = {col[j] for j in adj[i] if col[j] >= 0}
        return [c for c in range(palette) if c not in used]

    def lower_bounds():
        a_assigned = sum(costs[col[i]][0] for i in range(m) if col[i] >= 0)
        b_assigned = sum(costs[col[i]][1] for i in range(m) if col[i] >= 0)
        a_extra = b_extra = 0
        for i in range(m):
            if col[i] < 0:
                cand = feasible(i)
                if not cand:
                    return None
                a_extra += min(costs[c][0] for c in cand)
                b_extra += min(costs[c][1] for c in cand)
        a_lb, b_lb = a_assigned + a_extra, b_assigned + b_extra
        for x in range(n):
            rem = [i for i in incident[x] if col[i] < 0]
            if not rem:
                continue
            used_at_x = {col[i] for i in incident[x] if col[i] >= 0}
            cand = [c for c in range(palette) if c not in used_at_x]
            if len(cand) < len(rem):
                return None
            a_clique = a_assigned + sum(sorted(costs[c][0] for c in cand)[:len(rem)])
            b_clique = b_assigned + sum(sorted(costs[c][1] for c in cand)[:len(rem)])
            a_lb = max(a_lb, a_clique)
            b_lb = max(b_lb, b_clique)
        return a_lb, b_lb

    def rec(assigned):
        nodes[0] += 1
        lb = lower_bounds()
        if lb is None:
            proof.append((tuple(col), "no-color"))
            return
        a_lb, b_lb = lb
        if a_lb > a_bound:
            proof.append((tuple(col), "a-bound"))
            return
        if best[0] is not None and b_lb >= best[0]:
            proof.append((tuple(col), "b-bound"))
            return
        if assigned == m:
            p = cost_point(tuple(col), costs)
            if p[0] <= a_bound and (best[0] is None or p[1] < best[0]):
                best[0] = p[1]
                best[1] = tuple(col)
            return
        # MRV: cạnh chưa gán ít màu khả thi nhất, hòa thì bậc cao nhất
        i = min((i for i in range(m) if col[i] < 0),
                key=lambda i: (len(feasible(i)), -len(adj[i])))
        for c in sorted(feasible(i), key=lambda c: costs[c][1]):
            col[i] = c
            rec(assigned + 1)
            col[i] = -1

    rec(0)
    if best[1] is None:
        return None, None, nodes[0], proof
    return cost_point(best[1], costs), best[1], nodes[0], proof


def exact_front_epsilon(n, edges, palette, costs):
    """Toàn bộ mặt Pareto bằng epsilon-constraint: quét bound a giảm dần.
    Trả (mặt, tổng số nút B&B)."""
    front = []
    total_nodes = 0
    bound = None
    while True:
        if bound is None:
            # bound lỏng: cực tiểu b không ràng buộc a
            big = sum(max(c[0] for c in costs) for _ in edges) + 1
            bound = big
        point, col, nodes, _ = bnb_epsilon(n, edges, palette, costs, bound)
        total_nodes += nodes
        if point is None:
            break
        front.append(point)
        if point[0] == 0:
            break
        bound = point[0] - 1
    return pareto_front(front), total_nodes


# ---------- DP theo lớp màu (matching) ----------
def _matchings_containing(edges, mask, first):
    """Mọi matching con của mask chứa cạnh first, dạng mặt nạ cạnh."""
    u, v = edges[first]
    rest = [i for i in range(len(edges))
            if i != first and (mask >> i) & 1
            and u not in edges[i] and v not in edges[i]]
    out = []

    def rec(idx, chosen_mask, blocked):
        if idx == len(rest):
            out.append(chosen_mask)
            return
        i = rest[idx]
        rec(idx + 1, chosen_mask, blocked)
        a, b = edges[i]
        if a not in blocked and b not in blocked:
            rec(idx + 1, chosen_mask | (1 << i), blocked | {a, b})

    rec(0, 1 << first, {u, v})
    return out


def front_dp_matching(n, edges, palette, costs):
    """Mặt Pareto chính xác bằng DP theo lớp màu: xử lý từng màu một,
    mỗi màu nhận một matching (có thể rỗng); dp[mask] là tập điểm không
    bị trội của các tô màu từng phần phủ đúng mask bằng các màu đã xét.
    Nhanh hơn census nhiều bậc khi m lớn; đối chiếu census ở test."""
    m = len(edges)
    full = (1 << m) - 1
    # mọi matching của đồ thị (mặt nạ cạnh), liệt kê một lần
    matchings = [0]
    def rec(i, mask, blocked):
        if i == m:
            if mask:
                matchings.append(mask)
            return
        rec(i + 1, mask, blocked)
        u, v = edges[i]
        if u not in blocked and v not in blocked:
            rec(i + 1, mask | (1 << i), blocked | {u, v})
    rec(0, 0, set())
    sizes = {mm: bin(mm).count("1") for mm in matchings}
    dp = {0: {(0, 0)}}
    for c in range(palette):
        ndp = {mask: set(pts) for mask, pts in dp.items()}
        for mask, pts in dp.items():
            for mm in matchings:
                if mm & mask:
                    continue
                target = mask | mm
                k = sizes[mm]
                acc = ndp.setdefault(target, set())
                for (x, y) in pts:
                    acc.add((x + k * costs[c][0], y + k * costs[c][1]))
        dp = {mask: set(pareto_front(pts)) for mask, pts in ndp.items()}
    return pareto_front(dp.get(full, set()))


def kempe_component_front(edges, start, palette, costs, cap=200000):
    """Mặt Pareto của toàn bộ thành phần Kempe chứa start (mở rộng mọi
    tô màu, kể cả bị trội). Trả (mặt, số tô màu) hoặc (None, None) nếu
    thành phần vượt cap."""
    comp, _ = kempe_component(edges, start, palette, cap=cap)
    if comp is None:
        return None, None
    return pareto_front([cost_point(c, costs) for c in comp]), len(comp)
