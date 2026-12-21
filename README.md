# trinajstic-lab

Mô phỏng chính xác quy mô nhỏ **chỉ số Trinajstić của cây và số mũ
tới hạn**, theo Diego Pacheco, Vitor S. Ponciano, Simone Dantas,
*Trinajstić indices of trees: counterexamples to Wang et al.'s
theorem, a new proof of Furtula's conjecture, and critical exponents*
([arXiv:2612.29822](https://arxiv.org/abs/2612.29822), nộp
18/12/2026). Đã đọc abstract + toàn văn PDF 21 trang, Mục 1–4
(định nghĩa (1)–(2), hai họ phản ví dụ Mệnh đề 6–7, chứng minh
centroid Định lý 2, cực tiểu n=3..10 Bảng 5, số mũ tới hạn
Định lý 14/Mệnh đề 15).

Với cặp đỉnh không thứ tự {u,v}, n(u) là số đỉnh gần u hơn v,
n(v) đối xứng (đỉnh cách đều không tính cho phía nào). Chỉ số
Trinajstić NT(T) = Σ (n(u)−n(v))² và bản tổng quát
NT_α(T) = Σ |n(u)−n(v)|^α trên mọi cặp không thứ tự. Sao có
NT = (n−1)(n−2)². Lab liệt kê **mọi cây không đẳng cấu tới n=16**
(19.320 cây, dựng qua centroid/bicentral từ cây có gốc AHU, đối
chiếu dãy số đếm đã biết), hồ sơ hiệu |n(u)−n(v)| tính bằng công
thức trung điểm đường đi và đối chiếu định nghĩa gốc (BFS) trên
toàn bộ cây không nhãn n≤10 cùng cây có nhãn Prüfer n≤7. Số nguyên
chính xác, thư viện chuẩn thuần; riêng α_n kẹp bằng khoảng hữu tỉ
rộng 10⁻⁶, dấu hai đầu kiểm bằng Decimal 60 chữ số.

## Phát hiện chính (số chính xác, quy mô nhỏ)

- **Ngưỡng Furtula sắc và cực tiểu duy nhất mọi n=3..16**: đường đi
  P_n thắng n≤7 (NT = 2, 10, 30, 70, 140), rồi chổi đôi
  D(2,4,2)=238 (n=8), D(2,5,2)=382 (n=9), D(3,4,3)=574 (n=10) —
  khớp Bảng 5 của bài — và sao thắng duy nhất từ n=11 tới 16.
  Tại n=10 sao chỉ thua đúng **2** (576 so 574); tại n=11 cây thứ
  hai D(3,5,3)=816 chỉ hơn sao 6. Khe thứ hai không đơn điệu:
  6, 38, 50, 102, 134, 200 tại n=11..16.
- **α_n tính số lần đầu kèm cây cạnh tranh tường minh** (bài báo
  không in bảng thập phân, không xác định cây đạt min): α₄=1
  (P₄), α₅≈1,394955, α₆≈1,609062, α₇≈1,746496, α₈≈1,798555,
  α₉≈1,922917, α₁₀≈1,984903, α₁₁≈2,025674, α₁₂≈2,117806,
  α₁₃≈2,137284, α₁₄≈2,179651, α₁₅≈2,256840, α₁₆≈2,251169 —
  khớp 1<α_n<2 (5≤n≤10) và α_n>2 (n≥11). Cây cạnh tranh từ n=7
  luôn là **chổi đôi cân bằng D(a,k,a)**: D(2,3,2), D(2,4,2),
  D(2,5,2), D(3,4,3), D(3,5,3), D(3,6,3), D(4,5,4), D(4,6,4),
  D(5,5,5), D(5,6,5) tại n=7..16 — đúng họ bài báo dùng cho chặn
  tiệm cận, và ở quy mô này nó đạt min thật chứ không chỉ cho
  chặn trên. α_n không đơn điệu (α₁₆<α₁₅); tỉ lệ
  α_n/√(log₂n) tại n=16 là 1,126, còn xa giới hạn limsup ≤1.
  Chặn trên bằng chổi đôi cân bằng tốt nhất: α₂₀≤2,3890
  (D(6,8,6)), α₅₀≤2,7652 (D(18,14,18)), α₁₂₀≤3,0479
  (D(47,26,47)), tỉ lệ so √(log₂n) quanh 1,15–1,16 và giảm rất
  chậm — hội tụ về 1 nếu đúng sẽ rất chậm.
- **Hai phản ví dụ Wang tái lập nguyên văn**: sao đôi cân bằng
  chuyển một lá luôn làm NT tăng (n=10: S(4,4)=640 → S(3,5)=696;
  tăng cả ở n=6..9, dưới ngưỡng giả thiết n≥10 của Wang), và
  D(a,5,b) chuyển toàn bộ a lá một đầu sang đỉnh kề tăng đúng
  6a² (n chẵn) / 2a(2a−1) (n lẻ) tại mọi n=10..30 kiểm tra
  (n=11: 816 → 846). Lưới chổi đôi D(a,b+2,a) cho thấy vùng
  thắng sao rất hẹp: chỉ (a,b) ∈ {(1,0..3), (2,1..3), (3,2)}
  có NT < NT(sao) trong lưới a≤6, b≤6, và (1,4), (2,0) hòa sao.
- **α nguyên hai phía**: α=1 (Mostar tổng) sao thắng duy nhất mọi
  n=5..14 (n=4 hòa đường đi 6=6, đúng α₄=1); α=3 sao tụt hạng
  35/235 tại n=11, 61/3159 tại n=14, cây thắng là chổi đôi
  D(2,7,2) tại n=11; α=4 sao hạng 494/3159 tại n=14. Cực tiểu α=3,4
  vẫn thuộc họ chổi đôi/đường đi, không xuất hiện hình dạng mới
  tới n=14.
- **Cực tiểu cục bộ dưới phép dời lá tồn tại kể cả trên ngưỡng**:
  số cây không nhãn mà không phép dời một lá nào giảm NT là
  4, 4, 5, 6, 7, 8, 10 tại n=7..13 (gồm sao), tức 6 cây không-sao
  tại n=11, 9 tại n=13 — mọi chứng minh kiểu "dời lá giảm dần về
  sao" đều kẹt, đúng cơ chế hai phản ví dụ khai thác. Descent
  dời lá từ 100 cây có nhãn ngẫu nhiên (seed cố định) **không
  lần nào về được sao** tại n=12, 16, 20 (0/100 mỗi cỡ), luôn kẹt
  ở cực tiểu cục bộ cao hơn sao 38–2.514.
- **Cực đại là nhện tay dài 2**: NT lớn nhất n=7..14 duy nhất tại
  spider mọi tay dài 2 (cộng một tay dài 1 khi n chẵn), ví dụ
  n=13 sáu tay dài 2 cho 4242, gấp 2,92 lần sao; đường đi và sao
  đều xa cực đại. Census có nhãn Prüfer n≤8: tại n=8, min 238 có
  5.040 cây có nhãn đạt, sao 252 có 20.168 cây, trung vị 308,
  max 414 — cây có nhãn điển hình xa cực tiểu hơn sao nhiều.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 28 test
python3 benchmarks/bench_trinajstic.py     # 15 bảng, ~70 giây
```

## Giới hạn và hướng tiếp

Census chính xác dừng n=16 (19.320 cây); α_n tại n lớn hơn mới có
chặn trên qua chổi đôi cân bằng, chưa chứng minh họ này đạt min
ngoài n≤16. Chưa cài chứng minh centroid của bài (chỉ kiểm kết
luận), chưa xét cây hóa học bậc ≤4 riêng (Hệ quả 12), chưa có
công thức đóng NT của D(a,k,b) theo a,k,b. Hướng v0.2: census
n=17–18 bằng khử đẳng cấu nhanh hơn, công thức đóng hồ sơ chổi
đôi + tối ưu (a,k) giải tích cho α_n, cực tiểu α∈(2,3) theo n,
cực tiểu cục bộ dời lá phân loại theo họ, spider cực đại chứng
minh tay cho n lớn.

## English summary

Exact small-case laboratory for Trinajstić indices of trees
(arXiv:2612.29822): exhaustive unlabeled census to n=16 (19,320
trees) confirms the sharp Furtula threshold (star uniquely minimal
from n=11, losing by exactly 2 at n=10), reproduces both Wang et
al. counterexamples verbatim, and computes the critical exponents
α_n numerically for n=4..16 with the attaining competitor
identified — always a balanced double broom D(a,k,a) from n=7 on,
which the paper does not determine. Leaf-reattachment local minima
persist above the threshold and random leaf descent never reaches
the star (0/100 at n=12, 16, 20); the maximizer is the spider with
all arms of length 2. Standard library only, exact integer
arithmetic, 28 tests, 15 benchmark tables.
