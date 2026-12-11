# Thiết kế ngắn: `src/analyze_variants.py`

**Quy mô công việc:** Thay đổi nhỏ — thêm 1 module phân tích (`src/analyze_variants.py`), bộ test (`tests/test_analyze_variants.py`), file `requirements.txt`, và chạy xuất 4 kết quả trong `results/`.

## Mục đích & Lý do
Tổng hợp các bảng kết quả protein đã có để thấy 231 biến thể TEM (230 biến thể mang `missense` trong `reference_mutations.csv` + `TEM-239` chỉ có `inframe_insertion`) thay đổi ở vị trí codon nào, theo kiểu đột biến gì và mức độ thay đổi BLOSUM62 ra sao so với `TEM-1`.

## Mục tiêu, Ngoài phạm vi & Tránh làm
- **Mục tiêu:** Đọc `results/mutations_protein.csv`, `results/protein_impact.csv`, `results/reference_mutations.csv` và tạo:
  1. `results/variant_spectrum.csv` (`mut_type, n_changes, n_variants, fraction`)
  2. `results/hotspots.csv` (`codon, ambler, aa_ref, n_variants, frac_variants, n_distinct_alts, alts, mean_blosum62, known_site`)
  3. `results/figures/hotspot_lollipop.png`
  4. `results/figures/freq_vs_blosum.png`
  5. `requirements.txt` ở thư mục gốc repo.
- **Ngoài phạm vi:** Không sửa các script pipeline hiện có (`main.py`, `run_classify.py`, `run_impact.py`), không căn chỉnh lại từ FASTA thô.
- **Tránh làm:** Không gộp `synonymous` vào `hotspots.csv` hay `hotspot_lollipop.png` để tránh các vị trí đa hình thầm lặng (như codon 6, 132) che lấp các điểm nóng thay đổi amino acid; không dùng đường dẫn cứng chỉ chạy từ root mà hỗ trợ tham số `project_dir` để test bằng `tmp_path`.

## Ràng buộc
- Đọc trực tiếp 3 bảng trong `results/`: `mutations_protein.csv` (1.180 dòng / 231 biến thể), `protein_impact.csv` (1.180 dòng / 231 biến thể), và `reference_mutations.csv` (588 dòng / 230 biến thể).
- Lưu ý dữ liệu hiện tại: `reference_mutations.csv` được sinh từ toàn bộ các dòng missense của tập dữ liệu nên mọi đột biến missense hiện đều khớp tham chiếu; logic đối chiếu vẫn dùng tập khóa `(aa_position, aa_old, aa_new)` từ `reference_mutations.csv` để thay thế được bằng bảng tham chiếu chuẩn sau này.
- Sử dụng `matplotlib.use("Agg")` để vẽ ảnh không cần giao diện đồ họa.

## Các hướng tiếp cận đã cân nhắc
1. **Cách 1 — Python thuần (`csv`, `collections`) + `matplotlib`:** Không thêm phụ thuộc mới ngoài stdlib và `matplotlib`, bám sát `run_impact.py`, nhưng code gom nhóm dài hơn.
2. **Cách 2 (Đã chọn) — `pandas` + `matplotlib` + `requirements.txt`:** Dùng `pandas` (`read_csv`, `groupby`, `agg`) để tổng hợp bảng gọn rõ, dùng `matplotlib` (`Agg`) vẽ 2 biểu đồ, và thêm `requirements.txt` theo đúng cấu trúc ghi trong `README.md`.

## Quyết định chi tiết
- **`variant_spectrum.csv`:** Gom từ `mutations_protein.csv` theo `type`; `n_changes` = số dòng đột biến, `n_variants` = số biến thể duy nhất (`nunique`), `fraction = n_changes / tổng số dòng` (tổng bằng 1.0), sắp xếp giảm dần theo `n_changes`.
- **`hotspots.csv`:** Lọc các dòng `type == "missense"` từ `protein_impact.csv` và đối chiếu `(aa_position, aa_old, aa_new)` với `reference_mutations.csv`. Gom theo `codon` (`aa_position`):
  - `ambler`: vị trí theo hệ Ambler (`ambler_position`).
  - `aa_ref`: amino acid gốc của `TEM-1` (`aa_old`).
  - `n_variants`: số biến thể duy nhất có missense tại codon đó.
  - `frac_variants`: `n_variants / total_variants`, với `total_variants` là tổng số biến thể duy nhất trong `mutations_protein.csv` (231 trên dữ liệu thật).
  - `n_distinct_alts`, `alts`: số lượng và danh sách các `aa_new` duy nhất (sắp theo tần suất giảm dần rồi chữ cái, nối bằng `;`).
  - `mean_blosum62`: trung bình cộng điểm `blosum62` trên các dòng missense tại codon đó.
  - `known_site`: danh sách nhãn `label` khớp `reference_mutations.csv` (nối bằng `;`, rỗng nếu không khớp).
  - Sắp xếp giảm dần theo `n_variants`, rồi tăng dần theo `codon`.
- **`figures/hotspot_lollipop.png`:** Biểu đồ lollipop với trục `x = codon`, trục `y = n_variants` (chỉ tính `missense`), tô màu nổi bật và gắn nhãn Ambler cho các điểm nóng cao nhất.
- **`figures/freq_vs_blosum.png`:** Biểu đồ scatter mỗi thay thế `label` duy nhất (ví dụ `E104K`, 162 điểm trên dữ liệu thật) là một điểm với `x = blosum62`, `y = số biến thể` (giãn nhẹ theo trục x để tránh đè điểm cùng điểm BLOSUM62 nguyên) và gắn nhãn các thay thế xuất hiện nhiều nhất.
- **`requirements.txt`:** Liệt kê các thư viện chạy pipeline và kiểm thử của repo (`pandas`, `matplotlib`, `biopython`, `pytest`).

## Phần để lại cho bước cài đặt
- Thiết kế chi tiết tên hàm nội bộ, xử lý biên khi bảng đầu vào rỗng trong unit test, kích thước/DPI hình và bố trí nhãn không chồng chéo.
