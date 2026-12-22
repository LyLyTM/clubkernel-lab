# clubkernel-lab — xoá cạnh thành cụm đường kính ≤ 2, kernel theo girth

Mô phỏng chính xác trên đồ thị nhỏ cơ chế của bài toán **2-Club Cluster
Edge Deletion**, lấy cảm hứng từ abstract
[arXiv:2612.35164](https://arxiv.org/abs/2612.35164) (nộp 21/12/2026).
**Chỉ đọc abstract, chưa đọc toàn văn** — mô hình và quy tắc rút gọn
dưới đây là tái dựng tường minh, số liệu là của mô phỏng này, không
phải của bài báo. Số liệu bài báo công bố trong abstract: kernel tối đa
`6k` đỉnh / `5k` cạnh khi girth ≥ 6; kernel tuyến tính `185256k` đỉnh
khi girth ≥ 5 (dùng cấu trúc đồ thị Moore); kernel `4k²+6k` đỉnh khi
không có tam giác lẫn chu trình 5; không nén đa thức ở girth 4 chứa chu
trình 5 cảm sinh (trừ khi NP ⊆ coNP/poly); NP-complete ngay cả ở girth
cố định lớn tuỳ ý.

## Mô hình

Cho đồ thị `G`, xoá tối đa `k` cạnh sao cho mỗi thành phần liên thông
có đường kính ≤ 2. Đặt `k*` là số cạnh xoá tối thiểu. Tái dựng dùng
một đẳng thức then chốt, kiểm chứng đối chiếu vét cạn tập cạnh xoá:

> `k*` = chi phí cắt tối thiểu của một phân hoạch đỉnh thành các cụm
> cảm sinh liên thông đường kính ≤ 2
> = `m −` (số cạnh nội cụm tối đa trên các phân hoạch như vậy).

Lý do: xoá cạnh trong cùng thành phần không bao giờ có lợi (chỉ làm
tăng khoảng cách; tách thành phần tương đương phân hoạch mịn hơn), nên
tập xoá tối ưu đúng bằng các cạnh giữa các cụm. Hệ quả thứ hai: cặp
đỉnh ở khoảng cách ≥ 3 ("cặp xấu") không bao giờ có được kề chung hay
cạnh nối nhờ xoá cạnh, nên **mọi cặp xấu phải bị tách thành phần** —
đây là nguồn của chặn dưới đóng gói ở bảng 7.

Cấu trúc cụm theo girth (chứng minh ngắn, kiểm census ở bảng 2):

- **girth ≥ 6 hoặc không chu trình ⇒ cụm là sao.** Nếu `v` có hai đỉnh
  khoảng cách 2 qua hai kề khác nhau `a, b` thì cạnh giữa chúng tạo
  chu trình 5, không cạnh thì khoảng cách giữa chúng ≥ 4 (đường ngắn
  hơn tạo chu trình ≤ 5); vậy mọi đỉnh khoảng cách 2 bám cùng một kề
  `a`, và khi đó hoặc `v` phổ quát, hoặc `N(v) = {a}` và `a` phổ quát.
- **girth 5 ⇒ cụm có thể là đồ thị Moore**: `n ≤ Δ²+1`, đẳng thức ở
  `C5` (Δ=2) và Petersen (Δ=3) — đây là lý do hằng số kernel girth ≥ 5
  trong abstract phình tới `185256k`.
- **girth 4 / 3 ⇒ cụm phình tự do theo Δ**: `K_{2,t}`, `K_{3,3}`,
  chong chóng tam giác đều là 2-club với `n` tuỳ ý theo một phía.

Quy tắc rút gọn tái dựng (kiểm tính đúng ở bảng 5): bỏ thành phần đã là
2-club; **cắt lá có điều kiện** — giữ tối đa 1 lá cho mỗi đỉnh kề nếu
đỉnh đó có tối đa một kề không-phải-lá, ngược lại giữ tối đa 2. Cắt lá
vô điều kiện còn 1 là **sai** (360/2.856 đồ thị census n=6 đổi `k*`),
cắt còn 2 và bản có điều kiện không đổi `k*` trên toàn census. Cắt
song sinh (false/true twin) còn ≤ 2 cũng sai; còn 3 chưa thấy phản ví
dụ trong mẫu trồng song sinh.

## Phát hiện chính (benchmark 8 bảng, thư viện chuẩn thuần)

- **Census toàn bộ 32.768 đồ thị n=6**: `E[k*]` theo girth —
  3: 0,6016; 4: **1,2685** (cao nhất); 5: 0,8333; 6: 2,0000 (chỉ
  `C6` + đỉnh cô lập, 60 đồ thị); ∞: 0,9311. `P(k*=0)`: girth 3 là
  0,4996 nhưng girth 4 chỉ 0,1501 — chu trình 4 không tam giác khó
  "đã xong" hơn hẳn tam giác, khớp định tính ngưỡng girth 4 của
  abstract.
- **Cụm 2-club n=6**: girth 3 có 10.713 đồ thị không-sao, girth 4 có
  205, không chu trình chỉ 6 đồ thị và **cả 6 là sao**; không tồn tại
  2-club girth 5/6 trên 6 đỉnh (cần đúng `C5`/Petersen hoặc sao).
- **Họ có tên**: `P30` k*=9, `C30` k*=10 (n/k*=3), lưới 4×5 k*=13
  (n/k*=1,54), Heawood (girth 6) k*=11/14 đỉnh — cụm sao hoá đắt:
  xoá 11/21 cạnh. Petersen/K_{a,b}/chong chóng k*=0.
- **Khối lượng tốt treo cầu làm n/k\* không bị chặn ở đồ thị thô** ở
  mọi chế độ girth: sao t lá + cầu + gadget đường đi (girth ∞, k*=1,
  n tuỳ ý), sao + cầu + `C6` (girth 6, k*=3), `K_{2,t}` + cầu + `C5`
  cảm sinh (girth 4, k*=2, n/k* tới 11,5 và m/k* tới 18 ở t=14).
  Kernel `6k/5k` vì vậy là phát biểu về **thể hiện đã rút gọn**, không
  phải đồ thị gốc. Lõi rút gọn tái dựng đưa hai họ girth ≥ 6/∞ về đúng
  `n_core/k* ≤ 6`, `m_core/k* ≤ 5` (họ sao+đường đi chạm đúng biên
  6 đỉnh/5 cạnh ở k*=1), nhưng họ girth 4 + `C5` **không co lại chút
  nào** — khối lượng song sinh `K_{2,t}` sống sót qua mọi quy tắc ở
  đây, đúng tinh thần "không nén được" của abstract.
- **Greedy**: ball (lấy lân cận đóng của đỉnh bậc cao nhất) sụp ở đồ
  thị đặc — tỉ lệ trung bình 3,64, tối đa 12 lần tối ưu ở `G(12,0,5)`,
  và ngay cả `K_{2,8}` (k*=0) cũng bị cắt cạnh; grow (thêm đỉnh lợi
  cạnh nội cụm nhất còn giữ 2-club) giữ tỉ lệ trung bình ≈1,24 ở đồ
  thị ngẫu nhiên nhưng thua ball trên cây (1,31–1,45 so 1,18).
- **Chặn dưới đóng gói cặp xấu** (đường chứng nhân rời cạnh): khoảng
  hở `k* − LB` trung bình 0,95–2,25, chặt chỉ 3–14/40 mẫu — một cạnh
  xoá tách được nhiều cặp xấu cùng lúc nên đóng gói rời cạnh yếu.
- **Bộ giải chính xác**: DP tập con `G(14,0,3)` ≈0,069s; nhánh theo cụm
  của đỉnh ứng viên nhỏ nhất, sinh cụm include-first kèm cắt tỉa
  branch-and-bound theo cạnh cắt bắt buộc, giải `P30/C30` trong 30/85
  trạng thái, lưới 4×5 trong 2.115 trạng thái, Heawood 557 trạng
  thái, họ sao treo cầu t=20 trong 2 trạng thái — so với quét `2^m`
  tập xoá. Liệt kê mọi cụm con của một sao là `2^t` cụm hợp lệ; không
  có cắt tỉa theo cạnh cắt bắt buộc, họ treo cầu nổ lên 2.097.156
  trạng thái/47 giây.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 -m benchmarks.bench
```

## English summary

Exact small-graph simulation of 2-Club Cluster Edge Deletion
(arXiv:2612.35164, abstract only; model and reduction rules are an
explicit reconstruction). Optimal deletions equal a minimum-cut
partition into induced diameter-≤2 clusters. Census of all graphs on
6 vertices by girth; girth ≥ 6 (or acyclic) 2-clubs are exactly stars,
girth-5 clusters can be Moore graphs (C5, Petersen, n = Δ²+1);
bridge-attached good mass makes raw n/k* unbounded in every girth
regime, while a reconstructed core (drop good components + conditional
leaf cap) meets the abstract's 6k-vertex/5k-edge kernel bounds on the
girth ≥ 6 families but does not shrink the girth-4 induced-C5 family at
all. Unconditional leaf cap 1 and twin caps ≤ 2 are unsound (explicit
counterexamples); ball greedy collapses on dense graphs (up to 12×
optimal) while grow greedy stays ≈1.24×; bad-pair witness packing is a
weak lower bound. Pure standard library.
