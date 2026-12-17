# Kịch bản Video Tổng kết Thuật toán End-to-End (Nhóm 3)

- **Thời lượng mục tiêu:** ~2 phút (~120 giây)
- **Định dạng xuất:** MP4 Full HD `1920×1080 @ 60fps` ([output/blatem_algorithm_overview.mp4](output/blatem_algorithm_overview.mp4))
- **Phong cách đồ họa:** 3Blue1Brown tối giản trên **nền sáng Beamer** (`#FFFFFF`, mực `#0F172A`, `Teal #0F766E`, `Coral #DC2626`, `Amber #D97706`) để chiếu nối trực tiếp ngay sau Slide 17.
- **Lồng tiếng:** `edge-tts` giọng `vi-VN-HoaiMyNeural` (`rate="+5%"`).

> **Cách thay giọng đọc thật của nhóm (tùy chọn):**
> 1. Ghi âm 6 file MP3 tương ứng vào `video/audio/s01_hook.mp3` ... `video/audio/s06_end_to_end_close.mp3`.
> 2. Chạy `uv run --python 3.12 --with manim python video/blatem_overview.py --skip-tts --quality high` — script sẽ tự đo độ dài file âm thanh mới qua `ffprobe` và căn lại nhịp chuyển cảnh tự động.

---

## Sợi chỉ đỏ dữ liệu xuyên suốt: Biến thể `TEM-3` vs Tham chiếu `TEM-1`

- **Input:** `TEM-3_cds.fasta` (`861 nt`), `TEM-3.gb` → chuẩn hóa `TEM-3.fasta` (`861 nt`) & dịch ORF `286 aa`.
- **Gióng hàng DNA (`global_alignment.py`, `+2 / -1`, `gap = -2`):** `8` đột biến thay thế điểm (`18 T→C`, `109 C→A`, `138 A→G`, `304 G→A`, `396 T→G`, `474 T→C`, `706 G→A`, `717 G→A`).
- **Phân loại Codon (`classify_mutations.py`):** `5` đồng nghĩa (`F6F, E46E, A132A, T158T, G239G`) + `3` sai nghĩa (`Q37K`, `E102K`, `G236S`).
- **Gióng hàng Protein (`protein_align.py`, `BLOSUM62`, `gap = -4`):**
  - Lát cắt quanh vị trí 102 (`100–103`): `TEM-1 = LVEY`, `TEM-3 = LVKY`.
  - Ô `(E, K)` trên `BLOSUM62` = `+1` → bước chéo `8 + 1 = 9` (thắng mở gap `4 - 4 = 0`), kết thúc `Y–Y (+7) = 16`.
  - Toàn chuỗi `286 aa`: Score `1454`, `Identity = 283/286 = 98,95%`, `Similarity = 285/286 = 99,65%` (vì `Q→K (+1)` và `E→K (+1)` là `BLOSUM62 > 0`, còn `G→S (0)` không tính).
- **Đầu ra & Họ hàng (`protein_impact.py`, `summarize_results.py`, `upgma.py`):**
  - Quy đổi Ambler (`+2` cho pos ≤ 236): **`Q39K`**, **`E104K`**, **`G238S`**.
  - Kiểm tra chéo 2 nhánh: `n_missense (3) == mismatches (3)` → **`check = True`**.
  - Ma trận khoảng cách $d = 1 - \text{identity}$ nối `TEM-1` với `SHV-1 (64,9%)`, `CTX-M-15 (37,8%)`, `AmpC (23,9%)`, `OXA-48 (22,6%)` dựng cây **UPGMA**.

---

## Bảng phân cảnh & Lời thoại chi tiết

| Cảnh | Mốc dự kiến | Trọng tâm trực quan (3b1b) | Lời thoại lồng tiếng (`audio/<id>.mp3`) |
| :--- | :---: | :--- | :--- |
| **01. Mở hộp đen**<br>`s01_hook` | `0:00 – 0:13` | Thu 231 biến thể về thẻ `TEM-3_cds.fasta` + `TEM-3.gb` (`861 nt`) cạnh `TEM-1`. Dàn 4 khối pipeline; khóa spotlight vào khối 3 (`Protein & BLOSUM62`). | *"Sau các con số thống kê trên slide, hãy cùng mở hộp đen thuật toán: theo chân biến thể thực tế TEM-3 đi từ tệp dữ liệu thô đầu vào đến kết quả cuối cùng, và xem điều gì thực sự thay đổi khi chuyển từ gióng hàng DNA sang Protein."* |
| **02. Lướt nửa đầu**<br>`s02_dna_codon` | `0:13 – 0:34` | Tách 2 nhánh: nhánh dưới quét 6 khung đọc ORF → `proteins.fasta` (`286 aa`); nhánh trên kiểm tra `{A,C,G,T}` + gióng hàng DNA → `8` đột biến → bộ lọc codon gạt `5` đồng nghĩa, giữ `3` sai nghĩa (`Q→K, E→K, G→S`). | *"Ở nửa đầu quen thuộc, dữ liệu thô tách làm hai nhánh: một nhánh quét sáu khung đọc mở, cắt chuẩn vùng CDS thành chuỗi 286 amino acid; nhánh kia kiểm tra ký tự A-C-G-T rồi gióng hàng DNA toàn cục với TEM-1, tìm ra tám đột biến điểm. Khi gom vào từng bộ ba codon, năm đột biến đồng nghĩa bị lọc lại, chỉ còn ba đột biến sai nghĩa đi tiếp sang cấp độ protein."* |
| **03. Chính sách điểm**<br>`s03_policy_contrast` | `0:34 – 0:56` | Hiện công thức $D(i,j)$ 3 hướng của Needleman–Wunsch. Trái: bảng `4×4` DNA đồng phục (`+2` đường chéo, `-1` ngoài đường chéo, `g = -2`). Morph sang Phải: bảng nhiệt `20×20 BLOSUM62` (`g = -4`). | *"Bước sang gióng hàng protein, khung quy hoạch động ba hướng của Needleman–Wunsch vẫn giữ nguyên, nhưng chính sách chấm điểm thay đổi hoàn toàn. Với bốn chữ cái DNA, mọi cặp khớp đều cộng hai, mọi cặp lệch đều trừ một. Nhưng với hai mươi amino acid mang kích thước, điện tích và mức bảo tồn rất khác nhau, hàm điểm phải thay bằng ma trận hai mươi nhân hai mươi BLOSUM62, cùng mức phạt gap trừ bốn."* |
| **04. Giải phẫu BLOSUM62**<br>`s04_blosum_anatomy` | `0:56 – 1:24` | Phóng lớn heatmap `20×20` từ `data/blosum62.txt`. Quy luật 1: đường chéo không đều (`A–A +4`, `E–E +5`, `Y–Y +7`, `C–C +9`, `W–W +11`). Quy luật 2: ngoài đường chéo chia 3 miền (`Q–K +1`, `E–K +1` Teal; `G–S 0` Amber; `R–S -1`, `D–W -4` Coral). | *"Nhìn vào bản đồ nhiệt BLOSUM62, có hai quy luật khác hẳn DNA. Thứ nhất, ngay trên đường chéo chính, điểm khớp không hề bằng nhau: giữ nguyên Alanine phổ biến chỉ cộng bốn, nhưng bảo tồn được Tryptophan hiếm và cồng kềnh được thưởng tới cộng mười một. Thứ hai, các ô lệch ngoài đường chéo được thống kê từ những khối protein bảo tồn: thay thế gần gũi mang điểm dương như Q sang K hay E sang K đạt cộng một; G sang S bằng không trung tính; còn những thay thế xa lạ bị phạt điểm âm."* |
| **05. Bảng DP & Similarity**<br>`s05_dp_similarity` | `1:24 – 1:45` | Bảng DP $5\times5$ trên lát cắt `LVEY` vs `LVKY`: tia sáng từ ô `(E, K) = +1` trên `BLOSUM62` đưa đường chéo lên `8 + 1 = 9`, thắng mở gap `0`, chốt `16`. Thu ra `286` cột `TEM-3`: `Identity = 283/286 (98,95%)` vs `Similarity = 285/286 (99,65%)`. | *"Khi chạy quy hoạch động trên lát cắt thật quanh vị trí 102 của TEM-3, tại ô E gặp K, thuật toán hút điểm cộng một từ BLOSUM62 để đạt chín điểm theo hướng chéo, vượt xa mức không điểm nếu mở gap. Trên toàn chuỗi 286 vị trí, nhờ cộng thêm hai thay thế điểm dương này, độ tương đồng Similarity của TEM-3 đạt 99,65%, cao hơn mức khớp tuyệt đối Identity 98,95%."* |
| **06. Khép vòng End-to-End**<br>`s06_end_to_end_close` | `1:45 – 2:03` | Quy đổi Ambler (`Q39K, E104K, G238S`) vào `protein_impact.csv`; 2 nhánh `3 == 3` bật khóa `check = True`; nhân bản gióng hàng sang `SHV-1, CTX-M-15, AmpC, OXA-48` → `d = 1 - identity` → cây `UPGMA`; zoom-out toàn bộ pipeline. | *"Cuối cùng, đầu ra protein được gắn nhãn tọa độ chuẩn Ambler, đồng thời khóa kiểm tra chéo khớp tuyệt đối ba trên ba với nhánh phân loại codon. Khi lặp lại phép gióng hàng Blosum 62 này với các họ enzyme khác, ma trận khoảng cách một trừ identity sẽ dựng nên cây phân cụm họ hàng, khép kín trọn vẹn toàn bộ quy trình."* |
