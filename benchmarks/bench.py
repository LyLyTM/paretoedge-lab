"""Benchmark 8 bảng cho paretoedge-lab. Chạy: python3 -m benchmarks.bench"""
import random
import time
from fractions import Fraction

from paretoedge.core import (
    all_colorings, complete_bipartite, complete_graph, cost_point,
    cycle_graph, epsilon_factor, exact_front_epsilon, fractional_lp,
    front_dp_matching, front_with_witnesses, greedy_coloring, grid_graph,
    hypervolume, kempe_component, kempe_component_front,
    kempe_pareto_search,
    makespan_maxload_point, makespan_weighted_point, pareto_front,
    path_graph, petersen_graph, random_graph, star_graph, supported_points,
    verify_lp_certificate, weighted_sum_best,
)

COSTS = [(0, 12), (2, 7), (3, 3), (7, 2), (12, 0)]


def table1_structured():
    print("== 1. Mặt Pareto đồ thị cấu trúc (DP matching, bảng màu 5) ==")
    graphs = [("path8", path_graph(8)), ("cycle8", cycle_graph(8)),
              ("cycle9", cycle_graph(9)), ("star6", star_graph(6)),
              ("K5", complete_graph(5)), ("K6", complete_graph(6)),
              ("K3,4", complete_bipartite(3, 4)),
              ("grid3x3", grid_graph(3, 3)), ("petersen", petersen_graph())]
    for name, (n, edges) in graphs:
        t = time.time()
        front = front_dp_matching(n, edges, 5, COSTS)
        sup = supported_points(front)
        print(f"{name:9s} m={len(edges):2d} |front|={len(front):3d} "
              f"supported={len(sup):3d} unsupported={len(front)-len(sup):3d} "
              f"({time.time()-t:.2f}s) dau={front[0]} cuoi={front[-1]}")


def table2_random():
    print("\n== 2. Đồ thị ngẫu nhiên n=6 p=0.5, 30 seed (census) ==")
    sizes, unsup, total = [], 0, 0
    for seed in range(30):
        n, edges = random_graph(6, 0.5, seed)
        cols = all_colorings(n, edges, 5)
        front, _ = front_with_witnesses(cols, lambda c: cost_point(c, COSTS))
        sizes.append(len(front))
        unsup += len(front) - len(supported_points(front))
        total += len(front)
    print(f"|front| trung bình {sum(sizes)/len(sizes):.2f}, "
          f"min {min(sizes)}, max {max(sizes)}; "
          f"unsupported {unsup}/{total} = {unsup/total:.1%}")


def table3_cost_curves():
    print("\n== 3. Hình dạng đường chi phí màu (20 seed n=6 p=0.5) ==")
    sets = [("loi-vua", [(0, 12), (2, 7), (3, 3), (7, 2), (12, 0)]),
            ("binh-phuong", [(0, 16), (1, 9), (4, 4), (9, 1), (16, 0)]),
            ("lom-giua", [(0, 10), (4, 9), (5, 5), (9, 4), (10, 0)]),
            ("doc", [(0, 20), (3, 18), (8, 8), (18, 3), (20, 0)]),
            ("tuyen-tinh", [(0, 8), (2, 6), (4, 4), (6, 2), (8, 0)])]
    for name, costs in sets:
        sizes, unsup, total = [], 0, 0
        for seed in range(20):
            n, edges = random_graph(6, 0.5, 100 + seed)
            front = front_dp_matching(n, edges, 5, costs)
            sizes.append(len(front))
            unsup += len(front) - len(supported_points(front))
            total += len(front)
        print(f"{name:12s} |front| TB {sum(sizes)/len(sizes):5.2f} "
              f"unsupported {unsup}/{total} = {unsup/total:.1%}")


def table4_makespan():
    print("\n== 4. Mô hình makespan (n=6 p=0.5, trọng số 1..9, bảng màu 5) ==")
    for label, fn in [("makespan vs tong-trong-so", makespan_weighted_point),
                      ("makespan vs tai-max", makespan_maxload_point)]:
        sizes, single = [], 0
        for seed in range(30):
            n, edges = random_graph(6, 0.5, seed)
            rng = random.Random(1000 + seed)
            w = [rng.randint(1, 9) for _ in edges]
            cols = all_colorings(n, edges, 5)
            front, _ = front_with_witnesses(cols, lambda c: fn(c, w))
            sizes.append(len(front))
            single += len(front) == 1
        print(f"{label:28s} |front| TB {sum(sizes)/len(sizes):.2f} "
              f"max {max(sizes)} don-diem {single}/30")


def table5_weighted_sum():
    print("\n== 5. Weighted-sum quét lambda vs mặt đầy đủ (30 seed) ==")
    ratios, epss, missed = [], [], 0
    for seed in range(30):
        n, edges = random_graph(6, 0.5, seed)
        front = front_dp_matching(n, edges, 5, COSTS)
        sup = supported_points(front)
        found = {weighted_sum_best(front, Fraction(k, 40)) for k in range(41)}
        missed += len(front) - len(found)
        ref = (max(p[0] for p in front) + 5, max(p[1] for p in front) + 5)
        ratios.append(hypervolume(sup, ref) / hypervolume(front, ref))
        e = epsilon_factor(sup, front)
        if e is not None:
            epss.append(e)
    print(f"diem weighted-sum bo sot tong {missed}; "
          f"hypervolume supported/true TB {float(sum(ratios)/len(ratios)):.4f} "
          f"min {float(min(ratios)):.4f}; "
          f"epsilon TB {float(sum(epss)/len(epss)):.4f} max {float(max(epss)):.4f}")


def table6_kempe():
    print("\n== 6. Tìm kiếm Kempe (30 seed n=6 p=0.5) ==")
    greedy_fail = 0
    full_a, full_c, ratios_a, ratios_c, visited = 0, 0, [], [], []
    for seed in range(30):
        n, edges = random_graph(6, 0.5, seed)
        front = front_dp_matching(n, edges, 5, COSTS)
        starts = [greedy_coloring(n, edges, 5, COSTS, Fraction(k, 2))
                  for k in range(3)]
        if all(s is None for s in starts):
            greedy_fail += 1
            # điểm khởi đầu dự phòng: tô màu đầu tiên của census
            starts = [all_colorings(n, edges, 5)[0]]
        found_a, vis = kempe_pareto_search(edges, starts, 5, COSTS)
        found_c, comp_size = kempe_component_front(
            edges, next(s for s in starts if s is not None), 5, COSTS)
        ref = (max(p[0] for p in front) + 5, max(p[1] for p in front) + 5)
        full_a += found_a == front
        full_c += found_c == front
        visited.append(vis)
        ratios_a.append(hypervolume(found_a, ref) / hypervolume(front, ref))
        ratios_c.append(hypervolume(found_c, ref) / hypervolume(front, ref))
    print(f"greedy ket ca 3 lambda: {greedy_fail}/30")
    print(f"archive-chi-mo-rong-khong-bi-troi: du mat {full_a}/30, "
          f"hypervolume TB {float(sum(ratios_a)/len(ratios_a)):.4f} "
          f"min {float(min(ratios_a)):.4f}, da tham TB "
          f"{sum(visited)/len(visited):.0f}")
    print(f"toan-thanh-phan-Kempe: du mat {full_c}/30, "
          f"hypervolume TB {float(sum(ratios_c)/len(ratios_c)):.4f} "
          f"min {float(min(ratios_c)):.4f}")
    print("-- thanh phan Kempe so voi toan bo to mau --")
    for name, (n, edges), pal in [("cycle5", cycle_graph(5), 4),
                                  ("cycle6", cycle_graph(6), 4),
                                  ("K4", complete_graph(4), 4),
                                  ("grid2x3", grid_graph(2, 3), 4)]:
        cols = all_colorings(n, edges, pal)
        comp, dist = kempe_component(edges, cols[0], pal)
        print(f"{name:8s} palette={pal} tong={len(cols)} "
              f"thanh-phan={len(comp)} duong-kinh-tu-diem-dau={max(dist.values())}")


def table7_lp():
    print("\n== 7. Thư giãn LP phân số scalar hoá (10 seed n=6) ==")
    for k in range(5):
        lam = Fraction(k, 4)
        gaps, rels, certs = [], [], 0
        for seed in range(10):
            n, edges = random_graph(6, 0.5, seed)
            value, x, cert = fractional_lp(n, edges, 5, COSTS, lam)
            certs += verify_lp_certificate(n, edges, 5, COSTS, lam,
                                            value, x, cert)
            front = front_dp_matching(n, edges, 5, COSTS)
            ip = min(lam * p[0] + (1 - lam) * p[1] for p in front)
            gaps.append(ip - value)
            rels.append((ip - value) / ip if ip else Fraction(0))
        print(f"lambda={str(lam):4s} gap TB {float(sum(gaps)/len(gaps)):.2f} "
              f"max {float(max(gaps)):.2f} tuong-doi TB "
              f"{float(sum(rels)/len(rels)):.1%} chung-chi-dung {certs}/10")


def table8_bnb():
    print("\n== 8. B&B epsilon-constraint vs census vs DP (seed 0..5) ==")
    for seed in range(6):
        n, edges = random_graph(6, 0.5, seed)
        t = time.time()
        front_b, nodes = exact_front_epsilon(n, edges, 5, COSTS)
        tb = time.time() - t
        t = time.time()
        cols = all_colorings(n, edges, 5)
        tc = time.time() - t
        t = time.time()
        front_d = front_dp_matching(n, edges, 5, COSTS)
        td = time.time() - t
        print(f"seed={seed} m={len(edges)} |front|={len(front_b)} "
              f"khop={front_b == front_d} nut-B&B={nodes} "
              f"to-mau-census={len(cols)} "
              f"t-B&B={tb:.2f}s t-census={tc:.2f}s t-DP={td:.2f}s")


if __name__ == "__main__":
    t0 = time.time()
    table1_structured()
    table2_random()
    table3_cost_curves()
    table4_makespan()
    table5_weighted_sum()
    table6_kempe()
    table7_lp()
    table8_bnb()
    print(f"\nTong thoi gian: {time.time()-t0:.1f}s")
