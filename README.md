# hyperclinch-lab

Phòng thí nghiệm mô hình nhỏ, chính xác (exact) về **trung bình hoá ngân
sách ảo kiểu hyperbolic cho clinching auction** — ý tưởng từ bài
*Hyperbolic Budget Clinching* (Bach Q. Ha; arXiv:2612.39433, nộp
23/12/2026, https://arxiv.org/abs/2612.39433). Tác giả khẳng định: trung
bình hoá phân bổ/thanh toán của polyhedral clinching trên ngân sách ảo
`alpha*B` với mật độ hyperbolic dịch chuyển `f*(alpha) = 1/(alpha+b)`,
`b = 1/(e-2)`, trên `[0, 1+b]`, trung bình `E[alpha] = 1`, cải thiện xấp
xỉ phúc lợi so với benchmark envy-free tối ưu `EFO^W` từ 2 xuống
`e/(e-1) ≈ 1,582`, giữ feasibility/IC/IR/budget/envy-free; top-j agent
nhận ít nhất `1 - 1/e` phần phân bổ của mọi phân bổ envy-free khả thi đã
sắp xếp.

Lab này **chỉ đọc abstract**, không tái lập polyhedral clinching hay
chứng minh của tác giả. Mô hình dưới đây do lab tự định nghĩa tường minh
để đo cơ chế bằng số hữu tỉ exact (`Fraction`, thư viện chuẩn thuần,
census liệt kê trọn vẹn, không ngẫu nhiên).

## Mô hình

- Một vật chia được (position auction CTR `(1, 0, ..., 0)`), agent sắp
  xếp theo giá trị giảm dần, ngân sách công khai chung `B`; cung có thể
  không bán hết.
- Cơ chế gốc tại ngân sách ảo `alpha*B`: đồng hồ giá tăng dần, agent còn
  hoạt động (`p < v_i`) có nhu cầu `alpha*B/p`, mỗi agent *clinch* phần
  cung mà các agent khác không đòi. Phân bổ exact `Fraction`; thanh toán
  clinching chứa logarit nên là float.
- Trung bình hoá trên phân phối alpha rời rạc (nút/trọng số hữu tỉ,
  `E[alpha] = 1` exact): lưới hyperbolic `b = 1,4`, `A = 2,4` (xấp xỉ
  hữu tỉ của `b = 1/(e-2) ≈ 1,392`, `A ≈ 2,392`) và các phân phối đối
  chứng cùng trung bình 1: điểm `alpha = 1`, hai điểm, đều `[0,2]`,
  hyperbolic dịch mạnh `b = 0,2`, tam giác giảm.
- Benchmark `EFO` (phúc lợi envy-free tối ưu) tính bằng simplex hữu tỉ
  exact (quy tắc Bland), gồm cả CTR vị trí tổng quát qua ràng buộc
  permutahedron theo tập con.

## Phát hiện chính (số exact từ benchmark)

1. **Trung bình hoá là bảo hiểm worst-case, không phải cải thiện trung
   bình.** Census n=2 (105 instance): điểm `alpha = 1` tệ nhất 0,700
   phúc lợi/EFO, trung bình 0,9517; hyperbolic tệ nhất 0,8000 nhưng
   trung bình 0,9395, tốt hơn điểm ở 28/105 instance và tệ hơn ở đúng
   28/105. Đều `[0,2]` tệ nhất 0,8235 trong census này — hyperbolic
   không tối ưu cho mô hình rút gọn một vật, nó tối ưu cho bài toán của
   tác giả.
2. **Giới hạn `v1 >> v2`, `t = B/v2`: điểm tệ nhất đúng 2/3 tại `t = 1/2`**
   (phân bổ top `clamp(t, 1/2, 1)` so EFO `(1+t)/2`); hyperbolic liên
   tục nâng tại `t = 1/2` từ 0,5000 lên 0,6369 (tỉ lệ 0,8493) nhưng tệ
   nhất toàn cục của nó là 0,7857 tại `t = 1` — đúng nơi điểm đã tối ưu
   (`x1 = 1`) và trung bình hoá chỉ làm loãng. Bảo hiểm đắt nhất ở nơi
   không cần bảo hiểm.
3. **Khoảng Jensen đổi dấu theo `t`.** `E[x1(alpha)] - x1(1)` bằng 0 khi
   `t <= 0,1` (mọi alpha trong support vẫn ở vùng phẳng `x1 = 1/2`),
   dương quanh `t = 1/2` (hyperbolic +0,1368), âm từ `t = 0,75`
   (−0,0194) và sâu nhất tại `t = 1` (−0,2166): hàm đáp ứng
   `clamp(alpha*t, 1/2, 1)` lồi ở kink dưới, lõm ở kink trên.
4. **Phân phối phụ thuộc `t` khôi phục đúng EFO; phân phối cố định là
   cái giá của tính prior-free/IC.** Trộn `alpha ≈ 0` (x1 = 1/2) với
   `alpha = 1/t` (x1 = 1) ở trung bình 1 cho `x1 = (1+t)/2`, đúng phân
   bổ top của EFO. Hyperbolic cố định chỉ đạt 0,5053/0,6369/0,7310 tại
   `t = 0,25/0,5/0,75` so tối ưu 0,6250/0,7500/0,8750.
5. **Atom tại `alpha = 0` phá vỡ cơ chế.** Phân bổ clinching không liên
   tục tại ngân sách 0: ngân sách `1/1000` cho mỗi agent 1/2 với thanh
   toán ~0, ngân sách đúng 0 cho 0. Mật độ liên tục trên `[0, A]` tránh
   được điều này; mọi phân phối rời rạc trong lab đều có nút `alpha > 0`.
6. **n = 3, 4: worst-case cải thiện mạnh, trung bình giảm nhẹ, envy còn
   nguyên.** Census n=4 (280 instance): điểm tệ nhất 0,4167, hyperbolic
   0,7431; trung bình 0,9222 so 0,9148. Nhưng cơ chế gốc rút gọn này
   **không envy-free** khi n ≥ 3 (vi phạm envy tối đa 2,5000 ở điểm,
   0,9916 sau trung bình hoá) — khác polyhedral clinching của tác giả;
   trung bình hoá bảo toàn tính chất của cơ chế gốc chứ không tạo ra
   envy-freeness. Cung không bán hết tăng 22/280 → 63/280.
7. **Top-j share vượt mốc `1 - 1/e ≈ 0,6321` trong census n=4 sau trung
   bình hoá** (tệ nhất j=1/2/3: 0,7166/0,7601/0,7622) trong khi điểm
   `alpha = 1` tụt dưới mốc (0,5714/0,5000/0,4000) — nhất quán về hướng
   với khẳng định top-j của tác giả, trên mô hình rút gọn khác.
8. **Ngân sách được giữ nhờ trung bình, không nhờ từng alpha.** Thanh
   toán trung bình tối đa 0,8670·B (hyperbolic, instance kiểm tra) dù
   alpha tối đa 2,2879; lệch trung bình `E[alpha] = 1,1` đẩy lên
   0,9429·B — vẫn dưới B ở instance này vì thanh toán clinching thường
   dưới trần `alpha*B`, nhưng bảo đảm lý thuyết mất ngay khi trung bình
   lệch.
9. **Độ nhạy shift `b` phẳng quanh giá trị của tác giả.** Tại `t = 1/2`,
   `E[x1]` đạt cực đại gần `b = 0,5–1,0` (0,6380) so `b = 1,4` (0,6368);
   `b` lớn cải thiện `t = 1` (0,8071 tại `b = 10`) nhưng thua ở
   `t = 1/2` (0,6294). Lưới 12 nút đã hội tụ trong 2·10⁻⁴ so tích phân
   liên tục.

## Chạy

```bash
python3 -m unittest discover -s tests -v
python3 -m benchmarks.bench
```

## English summary

Exact small-model lab for hyperbolic budget averaging over a clinching
auction (arXiv:2612.39433, abstract only). One divisible item, common
budget, rational alpha distributions with E[alpha] = 1 exactly, envy-free
optimal benchmark by exact rational simplex. Findings: averaging is
worst-case insurance, not a mean improvement (n=2 census worst
0.700 -> 0.800, mean 0.9517 -> 0.9395); in the v1 >> v2 limit the point
mechanism's worst ratio is exactly 2/3 at t = B/v2 = 1/2, hyperbolic
averaging lifts that point to 0.849 but its own worst case (0.786) sits
at t = 1 where the point mechanism is already optimal; a t-dependent
two-point distribution recovers the EFO top allocation exactly, so the
fixed hyperbolic density is the price of prior-freeness; an atom at
alpha = 0 breaks the mechanism (allocation is discontinuous at zero
budget); for n >= 3 the simplified base mechanism is not envy-free and
averaging preserves rather than creates that property.

## 中文摘要

基于 arXiv:2612.39433 摘要的精确小模型实验：单一可分物品、共同预算、
E[alpha]=1 的有理 alpha 分布、精确有理单纯形计算 envy-free 最优基准。
结论：平均化是 worst-case 保险而非均值改进；alpha=0 处的原子会破坏机制；
n>=3 时简化基础机制并非 envy-free，平均化只保持而非创造该性质。

## Giấy phép

MIT — xem `LICENSE`.
