# paretoedge-lab

Phòng thí nghiệm nhỏ kiểm chứng **mặt Pareto của tô màu cạnh đa mục
tiêu**: census/DP chính xác mặt Pareto, điểm phi lồi (unsupported) mà
weighted-sum bỏ sót, tìm kiếm Kempe-chain, thư giãn LP phân số kèm
chứng chỉ đối ngẫu kiểm tra bằng số hữu tỉ chính xác, và
branch-and-bound epsilon-constraint mang nhật ký chứng minh.

Nguồn cảm hứng: Om Amol Tathed, Md Abu Talhamainuddin Ansary, Bikash
Chandra Nayak, *Certified Pareto Fronts for Multi-Objective Edge
Coloring: Exact Dual Certificates, Kempe Search, and Proof-Carrying
Branch and Bound* (arXiv:2612.36252, nộp 22/12/2026). Lab **chỉ đọc
abstract**; abstract không nêu hàm mục tiêu cụ thể (phần số liệu còn
macro LaTeX chưa render), nên lab tự định nghĩa tường minh: mỗi màu
`c` trong bảng màu có cặp chi phí `(a_c, b_c)` (ví dụ giá và độ trễ
của kênh), hai mục tiêu là tổng `a` và tổng `b` trên mọi cạnh của một
tô màu cạnh hợp lệ. Hai mô hình phụ: (makespan, tổng có trọng số
`Σ w_e·color(e)`) và (makespan, tải trọng số lớn nhất của một lớp
màu). Lab không tái lập LP cấu hình/chứng nhận `1+ε` ở quy mô
10⁵ cạnh của tác giả. Thư viện chuẩn Python thuần, không phụ thuộc
ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests   # 22 test
python3 -m benchmarks.bench             # 8 bảng số liệu, ~45 giây
```

## Phát hiện chính (số liệu từ benchmark, seed cố định)

- **Mặt Pareto giàu và đa số phi lồi**: đồ thị ngẫu nhiên `n=6, p=0.5`,
  bảng màu 5, chi phí `(0,12),(2,7),(3,3),(7,2),(12,0)`: `|front|`
  trung bình 16,77 (min 7, max 23) và **264/503 điểm (52,5%) là
  unsupported** — không λ nào của weighted-sum tìm thấy. Quét λ bước
  1/40 bỏ sót tổng 313 điểm trên 30 instance; mặt supported-only giữ
  hypervolume trung bình 0,9700 (min 0,8911) và là xấp xỉ ε với
  ε trung bình 0,0836, max 0,1333.
- **Hình dạng đường chi phí quyết định tính phi lồi**: chi phí tuyến
  tính `(0,8),(2,6),(4,4),(6,2),(8,0)` cho **0/298 điểm unsupported**
  (mọi điểm nằm trên đường `a+b=8m`), trong khi đường dốc
  `(0,20),(3,18),(8,8),(18,3),(20,0)` cho 69,6% unsupported và mặt
  lớn nhất (trung bình 25,80). Lồi vừa 54,9%, bình phương 40,3%,
  lõm giữa 48,7%.
- **Cấu trúc ép mặt sụp hoặc phình**: sao 6 đỉnh, K₅, K₆ có mặt đúng
  1 điểm (buộc dùng mọi màu, tổng cố định); Petersen có 33 điểm với
  24 unsupported (73%), K₃,₄ có 13 điểm/9 unsupported, lưới 3×3 có
  23/11, path8/cycle8 có 31 điểm. Mặt đối xứng qua đường chéo khi
  chi phí đối xứng.
- **Makespan là mục tiêu đánh đổi yếu**: (makespan, tổng trọng số) có
  mặt đơn điểm ở 28/30 instance ngẫu nhiên — thêm một màu hiếm khi
  giảm được tổng `Σ w_e·color(e)`; (makespan, tải max) giàu hơn một
  chút (`|front|` trung bình 1,93, max 3, đơn điểm 9/30). Muốn mặt
  Pareto thật sự hai chiều phải có chi phí màu hai phía như mô hình
  chính.
- **Kempe search: kho lưu trữ là chi tiết chịu lực**. Tìm kiếm cục bộ
  chỉ mở rộng tô màu không bị trội từ 3 điểm greedy tìm đủ mặt ở
  26/30 instance, hypervolume trung bình 0,9882 (min 0,8345), thăm
  trung bình 286 tô màu; 4 instance hụt vì đường Kempe tới điểm cực
  trị phải đi qua tô màu bị trội. Mở rộng toàn bộ thành phần Kempe
  tìm đủ 30/30. Trong các ví dụ kiểm tra (cycle5/6, K₄, lưới 2×3,
  bảng màu 4) đồ thị Kempe liên thông toàn bộ, khoảng cách từ điểm
  đầu tối đa 6. Greedy theo thứ tự cạnh kẹt cả ba λ ở 4/30 instance
  dù tô màu hợp lệ tồn tại (Δ=5, bảng màu 5).
- **LP phân số chặt ở giữa, lỏng ở hai đầu**: thư giãn
  `x_{e,c} ≥ 0`, mỗi cạnh tổng theo màu = 1, mỗi đỉnh-màu tổng cạnh
  kề ≤ 1, scalar hoá λ: gap so nghiệm nguyên trung bình 7,0% tại
  λ=0 và λ=1 (max tuyệt đối 6,00 — phân số dùng màu rẻ nhất ở mọi
  cạnh tới trần đỉnh) nhưng chỉ 1,4–1,5% tại λ=1/4, 1/2, 3/4. Cả
  50/50 chứng chỉ đối ngẫu qua checker độc lập số hữu tỉ chính xác
  (khả thi nguyên thủy + khả thi đối ngẫu + hai giá trị bằng nhau);
  chứng chỉ bị sửa một tọa độ bị checker bác.
- **Epsilon-constraint đúng nhưng đắt; DP matching thắng cả hai**:
  B&B epsilon-constraint khôi phục toàn bộ mặt kể cả điểm phi lồi,
  khớp DP 6/6 instance kiểm tra, nhưng số nút (2.877–34.613) luôn
  vượt số tô màu census (720–4.440) — cận dưới theo cạnh + clique
  đỉnh còn yếu. DP theo lớp màu (mỗi màu một matching, tỉa điểm bị
  trội theo mặt nạ cạnh) nhanh nhất ở mọi instance và xử lý Petersen
  (15 cạnh) trong ~18 giây so với census 18,9 triệu tô màu.

## Kỹ thuật

- Census backtracking tô màu hợp lệ làm oracle; DP matching tính mặt
  chính xác không cần liệt kê tô màu, đối chiếu census trong test.
- Điểm supported kiểm tra bằng nhân chéo số nguyên (không float);
  hypervolume và ε-factor dạng `Fraction` chính xác.
- LP giải qua bài toán đối ngẫu bằng simplex quy tắc Bland trên
  `Fraction`; nghiệm nguyên thủy lấy từ giá bóng, checker độc lập
  kiểm chứng cả hai phía — đúng tinh thần "checker số nguyên chính
  xác, không cần LP solver" của abstract, ở quy mô đồ thị nhỏ.
- B&B epsilon-constraint ghi nhật ký lá (gán từng phần + lý do cắt:
  hết màu / cận a / cận b) làm chứng minh mang theo.

## Giới hạn và hướng tiếp

- Chỉ đọc abstract: định nghĩa mục tiêu, LP cấu hình và thuật toán
  chứng nhận của tác giả chưa được đối chiếu toàn văn.
- Quy mô nhỏ (`n ≤ 10`, `m ≤ 15`); DP matching vẫn mũ theo `m`.
- Hướng v0.2: đọc toàn văn đối chiếu mô hình mục tiêu thật; cận B&B
  mạnh hơn (LP tại nút, clique cạnh); Kempe archive có ε-lưới giữ
  điểm gần không bị trội; chứng nhận hypervolume từ cận LP theo λ;
  bảng màu Δ+1 so Δ+2 và đồ thị hai phía (Kőnig) mặt có cấu trúc gì.

## English summary

Exact small-scale lab for multi-objective edge coloring Pareto fronts:
census and matching-DP fronts, unsupported (non-convex) points missed
by weighted-sum scalarization (52.5% of front points on random
instances), Kempe-chain Pareto local search, a fractional LP
relaxation with exact rational dual certificates verified by an
independent checker, and proof-carrying epsilon-constraint
branch-and-bound. Pure Python standard library; 22 tests, 8 benchmark
tables.
