# Phân tích tiến hóa phân tử và ảnh hưởng của đột biến gene lên protein: đột biến kháng kháng sinh trên 231 biến thể gene *bla*TEM

Project cuối kì môn **MAT3390 – Nhập môn Tin sinh học** (Trường ĐH Khoa học Tự nhiên, ĐHQGHN).
GVHD: PGS.TS Nguyễn Thị Hồng Minh. Nhóm 3.

| Thành viên | MSSV | Vai trò |
|---|---|---|
| Trần Quang Tuấn | 24001719 | cụ thể ở báo cáo |
| Hoàng Thị Hải Hằng | 24001667 | cụ thể ở báo cáo |
| Đinh Thị Hồng Minh | 24001686 | ở phần báo cáo |

---

## 1. Mục tiêu

Gene *bla*TEM mã hóa β-lactamase TEM, enzyme làm vi khuẩn kháng kháng sinh nhóm β-lactam. Đề tài so sánh **231 biến thể** với TEM-1 (tham chiếu NG_050145.1, CDS 861 nt, protein 286 aa) để trả lời:

1. Mỗi biến thể có những đột biến nào ở mức DNA, thuộc loại nào (đồng nghĩa, sai nghĩa, vô nghĩa, indel, dịch khung)?
2. Đột biến đó đổi amino acid nào, ở vị trí nào (đánh số Ambler), khác nhau bao nhiêu theo BLOSUM62 và theo nhóm hóa học?
3. Những vị trí nào bị đột biến lặp lại nhiều nhất (hotspot)?
4. Các biến thể có còn thuộc họ TEM không, và TEM-1 liên hệ thế nào với các β-lactamase khác (SHV-1, CTX-M-15, AmpC, OXA-48)?

Các thuật toán chính **tự viết**, không gọi thư viện có sẵn:

- Needleman–Wunsch với gap tuyến tính (DNA: +2/−1/−2; protein: BLOSUM62, gap −4), độ phức tạp O(mn).
- Gotoh (gap affine, 3 ma trận M/X/Y) cho trường hợp đột biến liền kề như TEM-125.
- Gọi và phân loại đột biến từ cặp đã căn chỉnh, dịch ORF, tính identity, UPGMA.

Biopython chỉ dùng để đọc file GenBank/FASTA.

## 2. Kết quả chính

| Chỉ số | Giá trị |
|---|---|
| Số biến thể phân tích | 231 (từ 234 file thô, loại TEM-131 và TEM-249) |
| Đột biến mức DNA | 1.218 (1.208 thay thế, 3 chèn, 7 xóa) |
| Thay đổi mức codon | 1.180 (588 sai nghĩa, 583 đồng nghĩa, 9 indel/dịch khung) |
| Identity protein trung bình so với TEM-1 | 0,9910 (thấp nhất TEM-194: 0,9615) |
| Hotspot nhiều nhất | R164 (61 biến thể), E104 (53), G238 (44) |
| Đối chiếu với bảng tham chiếu | 585/593 dòng khớp (98,7%); 20 dòng lệch đều thuộc 6 biến thể có indel |
| Mô phỏng đột biến | 1.759/1.760 ca đúng (1.500 ca thay thế đều đúng) |
| Gap affine | Chỉ TEM-125 đổi kết quả: tuyến tính cho 2 gap, affine cho 5 sai khác khớp với DNA |
| Cây UPGMA | `((((TEM-1,SHV-1),CTX-M-15),AmpC),OXA-48)` |

Số liệu đầy đủ nằm trong `results/` và báo cáo ở `docs/`.

## 3. Cài đặt

Cần Python 3.10 trở lên (đã chạy trên Python 3.14, Windows).

```powershell
git clone <url-repo>
cd bla-tem-variant-analysis
python -m venv .venv
.venv\Scripts\Activate.ps1          # Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
pip install -e .
```

Check nhanh:

```powershell
python -m pytest tests/ -q
```

## 4. Cấu trúc thư mục

```
.
├── README.md, requirements.txt, pyproject.toml, .gitignore
├── data/
│   ├── blosum62.txt             ma trận BLOSUM62
│   ├── raw/
│   │   ├── gb/                  file GenBank gốc (234)
│   │   ├── full_genes/          gene đầy đủ theo từng accession (234)
│   │   ├── cds/                 CDS cắt theo chú thích (234)
│   │   ├── homologs/            protein họ hàng: SHV-1, CTX-M-15, AmpC, OXA-48
│   │   ├── blast_raw/           kết quả BLASTp thô (hit_titles.json)
│   │   └── accession_homologs.txt   danh sách accession họ hàng
│   └── clean/                   FASTA đã làm sạch, mỗi biến thể một file (234)
├── src/                         mã nguồn (mục 5)
├── tests/                       pytest
├── results/                     CSV/FASTA/Newick sinh ra từ pipeline
│   └── figures/                 hình dùng trong báo cáo và slide
├── docs/                        báo cáo
├── slides/                      slide
├── video/                       video mô phỏng thuật toán (mục 8)
└── notebooks/hand_example.ipynb ví dụ căn chỉnh tính tay
```

## 5. Mã nguồn `src/`

Nhóm theo vai trò. Mỗi script có thể chạy độc lập; xem tham số bằng `python src/<ten>.py --help`.

**Thuật toán chính**

| File | Chức năng |
|---|---|
| `fasta_io.py` | Đọc/ghi FASTA |
| `global_alignment.py` | Needleman–Wunsch cho DNA, gap tuyến tính |
| `protein_align.py` | Needleman–Wunsch cho protein với BLOSUM62 |
| `align_affine.py` | Gotoh, gap affine (mở −12, kéo dài −4), khởi tạo biên bằng NEG để phạt gap đầu/cuối |
| `translate_orf.py` | Tìm/cắt ORF theo chú thích CDS và dịch ra protein |
| `call_mutations.py` | Gọi đột biến từ cặp DNA đã căn chỉnh, gộp indel gần nhau |
| `classify_mutations.py` | Phân loại: đồng nghĩa, sai nghĩa, vô nghĩa, start_lost, stop_lost, inframe, frameshift |
| `protein_impact.py` | Đánh số Ambler, điểm BLOSUM62, nhóm hóa học IMGT |
| `identity_matrix.py` | Ma trận identity theo cặp |
| `upgma.py` | Dựng cây UPGMA, xuất Newick |

**Chạy pipeline và phân tích**

| File | Chức năng | Đầu ra chính |
|---|---|---|
| `check_raw.py` | Kiểm tra dữ liệu thô, bảng làm sạch | thống kê dữ liệu |
| `run_alignment.py` | Căn chỉnh DNA 231 biến thể với TEM-1 | `results/` DNA alignment |
| `run_classify.py` | Gọi và phân loại đột biến | `mutations_dna.csv`, `mutations_protein.csv` |
| `run_impact.py` | Ảnh hưởng lên protein | `protein_impact.csv` |
| `analyze_variants.py` | Hotspot, phổ đột biến, hình | `hotspots.csv`, `variant_spectrum.csv`, `results/figures/` |
| `fetch_homologs.py` | Tải protein họ hàng từ NCBI | `data/raw/homologs/` |
| `blast_analysis.py` | Tổng hợp kết quả BLASTp | `blastp_hits.csv` |
| `family_identity.py` | Identity TEM-1 với protein họ hàng, dựng cây | `family_vs_tem1.csv`, `family_tree.nwk` |
| `run_variants_vs_families.py` | Identity 231 biến thể với TEM-1 và họ hàng | `variants_vs_families.csv` |
| `check_motifs.py` | Kiểm tra 9 vị trí xúc tác (S70, K73, S130, D131, N132, E166, K234, S235, G236) | `motif_check.csv` |
| `compare_reference.py` | Đối chiếu kết quả với bảng tham chiếu | `validation.csv` |
| `summarize_results.py` | Tổng hợp số liệu | `summary.csv` |

**Kiểm chứng và so sánh thuật toán**

| File | Chức năng | Đầu ra |
|---|---|---|
| `simulate_mutants.py` | Sinh đột biến mô phỏng biết trước đáp án, kiểm tra pipeline | `simulation_results.csv` |
| `benchmark_align.py` | Đo thời gian và bộ nhớ theo độ dài | `benchmark_runtime.csv`, `runtime_vs_length.png` |
| `compare_gap_models.py` | Gap tuyến tính và affine trên 231 biến thể; `--sensitivity TEM-125` | `gap_model_comparison.csv`, `gap_sensitivity_tem125.csv` |
| `check_frameshift_affine.py` | Chèn/xóa mô phỏng: tuyến tính và affine | in ra màn hình; `--all-indels` chạy mọi ca indel |
| `compare_hamming_vs_alignment.py` | Hamming và identity căn chỉnh | `hamming_vs_alignment.csv` |

`main.py` là điểm vào chung của pipeline.

## 6. Thứ tự chạy pipeline

Chạy từ thư mục gốc repo.

```powershell
# B: dữ liệu và họ hàng
python src/check_raw.py
python src/fetch_homologs.py
python src/blast_analysis.py

# C: chạy thuật toán của A trên dữ liệu
python src/run_alignment.py
python src/run_classify.py
python src/run_impact.py
python src/analyze_variants.py
python src/family_identity.py
python src/run_variants_vs_families.py
python src/check_motifs.py
python src/summarize_results.py

# Kiểm chứng
python src/compare_reference.py
python src/simulate_mutants.py
python src/benchmark_align.py
python src/compare_gap_models.py
python src/compare_gap_models.py --sensitivity TEM-125
python src/check_frameshift_affine.py
python src/compare_hamming_vs_alignment.py
```

> Tên tham số có thể khác nhau giữa các script. Nếu lỗi thiếu tham số, chạy `--help` của script đó.

**BLASTp** chạy trên web NCBI, không chạy trong repo. 5 truy vấn đại diện (TEM-1, 2, 3, 10, 52), mỗi truy vấn giữ 10 hit đầu; kết quả lưu ở `results/TEM_*_blastp.csv` và `data/raw/blast_raw/`. Việc xác định 231 biến thể còn thuộc họ TEM dựa trên identity so với TEM-1 (≥ 96%), BLASTp chỉ xác nhận TEM-1 và các đại diện.

## 7. Kiểm thử

```powershell
python -m pytest tests/ -q
```

Các nhóm test: căn chỉnh (`test_align*.py`), gap affine, gọi và phân loại đột biến, dịch ORF, tác động protein, UPGMA, identity, FASTA, tải họ hàng, benchmark, đối chiếu tham chiếu, toy end-to-end (`test_end_to_end_toy.py`), pipeline video. Ghi con số "passed/skipped" ở dòng cuối của pytest vào báo cáo.

## 8. Báo cáo, slide, video

- **Báo cáo:** `docs/report.tex` (XeLaTeX, hai cột, BibTeX). Biên dịch: `xelatex report`, `bibtex report`, rồi `xelatex` hai lần.
- **Slide:** `slides/slide.html`, `slides/slide.pdf`, kịch bản nói `slides/slide_script.md`. Tạo lại bằng `docs/build_slides.ps1`.
- **Video mô phỏng thuật toán:** `video/`.
  - `VIDEO_SCRIPT.md`: kịch bản.
  - `generate_voiceover.py`: sinh giọng đọc vào `video/audio/`.
  - `blatem_overview.py`: dựng video.
  - Kết quả: `video/output/blatem_algorithm_overview.mp4`.

## 9. Phân công và mức tham gia

Đã có trong báo cáo

## 10. Hạn chế  

- `merge_nearby_indels` chỉ gộp indel cùng loại trong khoảng cách ≤ 3 nt, nên cặp chèn–xóa bù trừ (TEM-178, TEM-193) bị báo thành hai dịch khung.
- Gap affine với tham số cố định; kết quả TEM-125 ổn định khi mở gap từ −5 đến −12.
- Cây UPGMA giả định đồng hồ phân tử, chỉ phản ánh mức giống nhau; thứ tự AmpC và OXA-48 không đáng tin.
- Tần suất đột biến không đồng nghĩa với chọn lọc: nhiều biến thể có chung tổ tiên và dữ liệu thiên lệch do cách lấy mẫu.
- BLASTp chỉ chạy cho 5 đại diện.

## 11. Tài liệu tham khảo và công cụ AI

Danh sách tài liệu tham khảo có trong báo cáo của nhóm.  
Tham khảo AI:  
- Cách trích nguồn paper theo tiêu chuẩn IEEE  
- Tìm các paper liên quan đến đề tài  
- Fix + giải thích lỗi sai ở code  
- Sinh code phần tests  
- Sửa và hoàn thiện slide, report (cốt lõi do nhóm tự làm)  
- Sinh phần README (nhóm có chỉnh sửa lại)  
- Trợ giúp đọc paper nhanh hơn  

