# Kịch bản thuyết trình — Phân tích biến thể gene *bla*TEM (Nhóm 3)

> **Thời lượng mục tiêu:** ~12–13 phút (chừa ~2 phút hỏi đáp).  
> **Nguyên tắc phối hợp slide – lời nói:** Slide được thiết kế rất ít chữ, chỉ trưng số liệu, màu sắc và đồ họa trực quan. Phần **giải thích khái niệm, mạch nối và trực giác thuật toán** nằm hoàn toàn ở lời nói dưới đây.

---

## Phân công tổng thể

| Phần | Người trình bày | Phạm vi | Thời lượng | Trọng tâm câu chuyện |
| :--- | :--- | :--- | :---: | :--- |
| **Phần 1** | **Người 1** | Slide 1 – 5 | ~3'30" | Đặt vấn đề kháng kháng sinh, dữ liệu 231 biến thể và bản đồ pipeline |
| **Phần 2** | **Người 2** | Slide 6 – 11 | ~4'00" | Lần theo dấu vết đột biến từ DNA → Codon → Protein → TEM-3 & Điểm nóng |
| **Phần 3** | **Người 3** | Slide 12 – 17 | ~5'00" | Truy vết họ hàng, kiểm chứng 4 tầng, 2 ca biên thuật toán & Kết luận |

---

## Phần 1 — Người 1 (Slide 1–5)

### Slide 1 · Trang bìa (~20s)
- **Mục tiêu:** Chào hỏi ngắn gọn, tạo ấn tượng ngay từ phụ đề.
- **Lời nói gợi ý:**
  > "Xin chào thầy cô và các bạn, chúng mình là Nhóm 3. Hôm nay nhóm sẽ kể một câu chuyện ngắn về cuộc chạy đua giữa vi khuẩn và thuốc kháng sinh — cụ thể là câu chuyện *chỉ vài nucleotide đổi chỗ trên một gene cũng đủ làm thuốc mất tác dụng*. Đề tài của nhóm là: *Phân tích biến thể gene blaTEM và tác động lên protein*."

### Slide 2 · Vì sao vi khuẩn kháng được kháng sinh? (~45s)
- **Mục tiêu:** Kể mạch nhân quả `Gene → Enzyme → Kháng thuốc` mà không dùng thuật ngữ nặng.
- **Nhắc nhịp:** Chỉ tay lần lượt qua 3 ô `01 → 02 → 03`.
- **Lời nói gợi ý:**
  > "Kháng sinh nhóm beta-lactam — quen thuộc nhất là penicillin — tiêu diệt vi khuẩn bằng cách phá thành tế bào của chúng. Nhưng vi khuẩn không đứng yên: nhiều loài mang gene *bla*TEM để sản xuất ra enzyme beta-lactamase. Hãy tưởng tượng enzyme này như một chiếc kéo phân tử: nó cắt đứt vòng beta-lactam, khiến kháng sinh mất tác dụng trước khi kịp chạm vào vi khuẩn.
  > Ban đầu, phiên bản gốc là TEM-1 chỉ phá được các kháng sinh đời cũ. Nhưng qua thời gian, chỉ từ vài đột biến nhỏ tích lũy trên gene gốc TEM-1, hàng trăm biến thể mới đã ra đời và mở rộng khả năng kháng sang cả các thế hệ thuốc mới hơn."

### Slide 3 · Tập dữ liệu biến thể blaTEM từ NCBI (~45s)
- **Mục tiêu:** Giải thích vì sao chọn TEM-1 làm chuẩn và dữ liệu đã được làm sạch nghiêm túc.
- **Lời nói gợi ý:**
  > "Để kiểm chứng câu chuyện này bằng dữ liệu thật, nhóm thu thập toàn bộ họ gene *bla*TEM từ kho dữ liệu chuẩn NCBI Reference Gene Catalog, tổng cộng 234 bản ghi thô. Sau bước lọc trùng lặp và loại bỏ 2 chuỗi có ký tự lạ không phải A, C, G, T, nhóm giữ lại đúng **232 chuỗi sạch**: gồm **1 bản gốc TEM-1** dài 861 nucleotide (tương ứng 286 amino acid) và **231 biến thể** để đối chiếu trực tiếp."

### Slide 4 · Các câu hỏi trọng tâm của bài toán (~40s)
- **Mục tiêu:** Neo 4 câu hỏi lớn để người nghe theo dõi xuyên suốt 12 phút tiếp theo.
- **Lời nói gợi ý:**
  > "Trên tập dữ liệu 231 biến thể này, nhóm đặt ra 4 câu hỏi từ cấp độ phân tử nhỏ nhất đến bức tranh tiến hóa:
  > Thứ nhất, trên DNA, các biến thể khác TEM-1 ở đâu và theo kiểu nào?
  > Thứ hai, những thay đổi đó làm biến đổi bộ ba codon ra sao?
  > Thứ ba, lên đến protein thì hình hài enzyme thay đổi bao nhiêu?
  > Và cuối cùng, sau hàng trăm biến đổi như vậy, chúng có còn nằm chung một họ TEM hay đã tách ra thành họ khác?"

### Slide 5 · Pipeline tổng quan của bài toán (~55s)
- **Mục tiêu:** Cho người nghe thấy rõ **dự án giải quyết trọn vẹn vấn đề gì** qua 4 bước + lớp bảo chứng, đồng thời nhắc nhẹ tên các thuật toán lõi ở chân thẻ để người chấm nắm được công cụ thực hiện.
- **Mẹo nói miệng (không đưa công thức lên slide):** Giải thích nhanh *vì sao chọn Needleman–Wunsch toàn cục* (vì cần soi đủ 861 nucleotide từ đầu đến cuối để không sót đột biến nào, khác với gióng hàng cục bộ chỉ tìm đoạn giống nhất).
- **Lời nói gợi ý (kèm câu chuyển sang Người 2):**
  > "Để giải quyết trọn vẹn bốn câu hỏi đó từ dữ liệu thô, lộ trình của nhóm đi qua 4 bước nối tiếp và một lớp bảo chứng cuối cùng.
  > Bước một dùng **gióng hàng toàn cục Needleman–Wunsch** để chỉ mặt đặt tên từng vị trí khác biệt trên DNA so với bản gốc TEM-1 (chọn toàn cục vì chúng mình cần đếm đủ mọi đột biến từ đầu đến cuối gene). Bước hai kiểm tra khung đọc mở ORF 6 khung và giải mã xem biến đổi ở từng codon là âm thầm hay làm đổi amino acid. Bước ba dùng ma trận **BLOSUM62** và hệ đánh số **Ambler** để đo mức biến dạng protein và khoanh vùng điểm nóng. Bước bốn kết hợp **BLASTp, motif bảo tồn và cây UPGMA** để định vị quan hệ họ hàng.
  > Cuối cùng, toàn bộ kết quả đều phải đi qua lớp kiểm tra chéo, mô phỏng và **Gotoh Affine** trước khi nhóm dám rút ra kết luận.
  > Ngay bây giờ, bạn [Tên Người 2] sẽ trình bày những phát hiện đầu tiên từ DNA đến protein."

---

## Phần 2 — Người 2 (Slide 6–11)

### Slide 6 · Đột biến DNA chủ yếu là thay thế (~35s)
- **Mục tiêu:** Nhấn mạnh sự áp đảo tuyệt đối của đột biến thay thế điểm (99,2%).
- **Lời nói gợi ý:**
  > "Cảm ơn [Tên Người 1]. Khi chạy toàn bộ 231 biến thể qua thuật toán gióng hàng DNA, nhóm thu được **1.218 đột biến** — tức trung bình chỉ khoảng 5,3 đột biến trên mỗi biến thể.
  > Nhìn vào biểu đồ thanh ngang, điều đập vào mắt ngay lập tức là **99,2% (1.208 trường hợp)** đều là đột biến thay thế một nucleotide. Số ca xóa chỉ có 7 và số ca chèn chỉ có 3. Điều này hợp lý về mặt sinh học: nếu thêm hoặc bớt nucleotide tùy tiện, toàn bộ protein phía sau có thể bị hỏng hoàn toàn."

### Slide 7 · Tác động của đột biến ở mức codon (~40s)
- **Mục tiêu:** Làm nổi bật tỉ lệ ~1 : 1 giữa sai nghĩa và đồng nghĩa.
- **Lời nói gợi ý:**
  > "Đi sâu xuống cấp độ bộ ba codon, trong **1.180 thay đổi codon** ghi nhận được, bức tranh chia đôi gần như hoàn hảo: **588 thay đổi sai nghĩa (49,8%)** làm đổi amino acid, và **583 thay đổi đồng nghĩa (49,4%)** — tức DNA có đổi nhưng amino acid giữ nguyên. Chỉ vỏn vẹn **9 ca (0,8%)** liên quan đến chèn, xóa hoặc lệch khung. Vậy gần 600 đột biến sai nghĩa đó đã làm protein biến dạng nhiều hay ít?"

### Slide 8 · Mức độ bảo tồn trên chuỗi protein (~35s)
- **Mục tiêu:** Gây ngạc nhiên bằng độ tương đồng >99% dù có biến thể kháng thuốc mạnh.
- **Lời nói gợi ý:**
  > "Câu trả lời rất bất ngờ: protein vẫn giữ nguyên hình hài tới mức kinh ngạc. Độ tương đồng trung bình (identity) của 231 biến thể so với TEM-1 lên tới **99,10%**. Có biến thể chỉ khác bản gốc đúng **1 amino acid** (99,65%). Ngay cả biến thể khác biệt nhất trong cả tập dữ liệu là **TEM-194** cũng chỉ đổi **11 trên tổng số 286 amino acid**, giữ độ tương đồng 96,15%.
  > Vậy câu hỏi đặt ra là: *thay đổi ít như thế thì làm sao thay đổi được khả năng kháng kháng sinh?* Hãy nhìn vào một ví dụ thực tế rất nổi tiếng: TEM-3."

### Slide 9 · Ví dụ thực tế trên biến thể TEM-3 (~50s)
- **Mục tiêu:** Dùng TEM-3 để giải thích trực quan quy ước đánh số Ambler, trục phân bố BLOSUM62 và tác động sinh học.
- **Trực giác thuật toán:** Chỉ tay xuống trục BLOSUM62 ở nửa dưới slide để thấy các đột biến phổ biến đều nằm ở vùng điểm vừa phải (`-1` đến `+2`).
- **Lời nói gợi ý:**
  > "TEM-3 chỉ khác TEM-1 ở đúng **3 vị trí amino acid**: tại vị trí Ambler 39 (tức vị trí 37 trên chuỗi TEM-1) đổi Q thành K, vị trí 104 đổi E thành K, và vị trí 238 đổi G thành S. Nhóm quy đổi sang **số Ambler** — hệ tọa độ chuẩn quốc tế cho beta-lactamase lớp A — để đối chiếu chính xác với y văn.
  > Nhìn vào trục điểm **BLOSUM62** bên dưới, các thay thế xuất hiện nhiều nhất trên toàn bộ tập dữ liệu như E104K, Q39K, G238S hay R164S đều tập trung ở dải điểm vừa phải từ **`-1` đến `+2`**, gần như không nằm ở vùng cực âm (`≤ -2`). Trên riêng TEM-3, nghiên cứu của Salverda (2010) cho thấy Q39K phổ biến nhưng hiệu ứng riêng nhỏ, còn **E104K** và **G238S** mới là hai vị trí mở rộng phổ kháng thuốc."

### Slide 10 · Đột biến tập trung tại một số điểm nóng (~45s)
- **Mục tiêu:** Dẫn mắt người xem vào biểu đồ lollipop và lưu ý phản biện về tổ tiên chung.
- **Lời nói gợi ý:**
  > "Khi vẽ phân bố tất cả đột biến sai nghĩa dọc theo chiều dài gene trên biểu đồ que, ta thấy các gai đỏ vọt lên cực rõ: đứng đầu là **R164** (61 biến thể, 26%), tiếp theo là **E104** (23%), **G238** (19%) và **M182** (16%). Ba vị trí dẫn đầu trùng khớp với các điểm mở rộng phổ kháng trong tài liệu.
  > Tuy nhiên nhóm cũng lưu ý: tần suất xuất hiện cao không tự động chứng minh chọn lọc độc lập lặp lại nhiều lần, vì nhiều biến thể TEM chia sẻ chung một tổ tiên và cùng thừa hưởng các đột biến nền."

### Slide 11 · Tổng kết đặc điểm đột biến DNA và protein (~30s)
- **Mục tiêu:** Chốt nhanh Phần 2 để chuyển nhịp sang Người 3.
- **Lời nói gợi ý (kèm câu chuyển sang Người 3):**
  > "Tóm lại phần đầu: các biến thể khác TEM-1 dưới **1%** ở mức protein, **99,2%** là thay thế đơn nucleotide, nhưng không hề ngẫu nhiên — chúng tập trung vào những điểm nóng chức năng then chốt.
  > Vậy sau ngần ấy biến đổi qua hàng trăm phiên bản, các enzyme này có còn thuộc cùng họ TEM hay không? Phần tiếp theo xin mời bạn [Tên Người 3]."

---

## Phần 3 — Người 3 (Slide 12–17)

### Slide 12 · Các biến thể có còn thuộc họ TEM? (~40s)
- **Mục tiêu:** Giải thích bằng chứng nội bộ + lý do BLASTp không đủ để phân định ranh giới họ.
- **Lời nói gợi ý:**
  > "Cảm ơn [Tên Người 2]. Để trả lời câu hỏi thứ tư về quan hệ họ hàng, đầu tiên nhóm kiểm tra ở hai góc độ: toàn bộ 231 biến thể có độ tương đồng từ 96,15% đến 99,65% với TEM-1; và khi đem 5 đại diện chạy tìm kiếm **BLASTp** trên ngân hàng NCBI, cả 50 kết quả hàng đầu đều trả về **E-value = 0.0** và identity trên 98%.
  > Tuy nhiên, ở đây lộ ra một điểm thú vị: cơ sở dữ liệu đã bị 'bão hòa' bởi quá nhiều trình tự TEM giống hệt nhau. Nếu chỉ nhìn BLASTp, ta không thấy được khoảng cách với bên ngoài — buộc chúng mình phải bước ra so sánh với các họ beta-lactamase khác."

### Slide 13 · Khoảng cách giữa TEM-1 và các họ khác (~45s)
- **Mục tiêu:** Dùng biểu đồ thanh ngang cho thấy sự sụt giảm identity và 4 motif xúc tác lớp A theo phân loại Ambler.
- **Lời nói gợi ý:**
  > "Nhóm chọn 4 protein đại diện thuộc các họ và lớp Ambler khác nhau để gióng hàng với TEM-1 và kiểm tra 4 motif xúc tác đặc trưng của lớp A là **S70XXK, S130DN, E166 và K234S/TG**.
  > Hãy nhìn các thanh ngang tụt dần rất đẹp: cùng **lớp A** như TEM-1, **SHV-1** giống tới **64,9%** và **CTX-M-15** là **37,8%** — cả ba đều giữ trọn vẹn 4/4 motif lớp A. Nhưng khi bước sang **lớp C (AmpC)** và **lớp D (OXA-48)**, độ tương đồng rơi xuống còn **23,9%** và **22,6%**, đồng thời bộ motif lớp A không còn đầy đủ."

### Slide 14 · Cây phân cụm UPGMA giữa các họ enzyme (~40s)
- **Mục tiêu:** Giải thích trực giác thuật toán UPGMA (gom cặp gần nhất trước) và nêu rõ giả định đồng hồ phân tử.
- **Lời nói gợi ý:**
  > "Từ bảng khoảng cách vừa rồi, nhóm tự cài thuật toán phân cụm phân cấp **UPGMA** — về mặt trực giác, thuật toán liên tục tìm hai nhánh giống nhau nhất để gộp lại thành một cụm cha. Kết quả dựng ra cây như trên màn hình: TEM-1 và SHV-1 bắt cặp gần nhất, sau đó mới nối với CTX-M-15 để khép lại cụm lớp A, còn AmpC và OXA-48 nằm ở các nhánh ngoài cùng.
  > Nhóm cũng lưu ý thẳng thắn là UPGMA giả định tốc độ tiến hóa đều giữa các nhánh, nên cây này đóng vai trò minh họa trực quan khớp với phân loại Ambler."

### Slide 15 · Kiểm chứng độ tin cậy của pipeline (~50s)
- **Mục tiêu:** Xây dựng niềm tin tuyệt đối vào code tự cài + kể phát hiện thực chiến ở **TEM-102, TEM-162**.
- **Lời nói gợi ý:**
  > "Vì phần lõi thuật toán do nhóm tự lập trình từ đầu, nhóm kiểm chứng qua 4 tầng độc lập: giải đúng **1.759/1.760 ca mô phỏng** (riêng 1.500 ca thay thế đúng 100%); đồng nhất **225/226 ca** giữa gap tuyến tính và affine; khớp **585/599 bản ghi (97,7%)** với đột biến đã công bố; và **257/257 bài kiểm thử đơn vị** đều đạt.
  > Đặc biệt, phép kiểm tra chéo tự động đã giúp nhóm bắt được một lỗi ẩn rất thú vị: quy tắc kinh điển *'chọn ORF dài nhất trên 6 khung đọc'* bị đánh lừa bởi một codon `ATG` nằm ở thượng nguồn tại **TEM-102** và **TEM-162**, tạo ra protein 297 amino acid thay vì 286 — dẫn đến 11 gap giả dù DNA không hề chèn xóa. Nhóm đã sửa lại bước cắt ORF theo vùng CDS chuẩn và chạy lại toàn bộ pipeline."

### Slide 16 · Khác biệt giữa gap tuyến tính và affine (~60s)
- **Mục tiêu:** Slide "đắt giá" nhất với sinh viên chấm điểm — nhìn thẳng vào 2 khối alignment chồng dọc từng cột là hiểu ngay nguyên lý trượt gap!
- **Lời nói gợi ý:**
  > "Bên cạnh lỗi ORF vừa rồi, **2 ca ngoại lệ** trên màn hình cho thấy vì sao cùng một bài toán gióng hàng nhưng chọn mô hình phạt gap khác nhau lại ra kết quả khác hẳn.
  > Bên trái là ca mô phỏng duy nhất bị sai (`frameshift_086`), nơi ta cấy đoạn chèn 4 chữ `GTAA` cạnh vùng lặp 5 chữ `G`. Nhìn vào khối gióng dọc ở trên: vì chữ `G` đầu tiên của đoạn chèn khớp luôn với vùng lặp `GGGGG`, mô hình tuyến tính (`-2` mỗi ký tự) vô tình tách thành 2 gap rời (`+1 nt` và `+3 nt`) mà điểm số vẫn giữ nguyên. Khi dùng **gap affine** phạt nặng lúc mở gap mới, thuật toán lập tức gộp chuẩn xác về 1 đoạn `----` liền mạch.
  > Bên phải là ca thực tế **TEM-125**, nơi DNA chỉ có 2 đột biến thay thế cạnh nhau (`R162S` và `W163R`), không hề mất amino acid nào. Nhìn từng cột gióng dọc: gap tuyến tính ham ghép chữ `R` lệch pha ở giữa để ăn điểm `+5` nên mở ra **2 gap ảo** (đạt `-3`, thắng `-4`). Còn gap affine phạt nặng mở gap nên giữ thẳng cột `RW` đối diện `SR`, khớp 100% với DNA gốc."

### Slide 17 · Kết luận chính và giới hạn nghiên cứu (~45s)
- **Mục tiêu:** Khép lại gọn ghẽ, súc tích và giữ chuẩn mực khoa học trung thực.
- **Lời nói gợi ý:**
  > "Khép lại phần trình bày, có 3 điều đọng lại từ đồ án của Nhóm 3:
  > Một là 231 biến thể *bla*TEM giữ trung bình **99,10%** giống TEM-1, nhưng biến đổi tập trung sắc nét tại các điểm nóng như R164, E104, G238.
  > Hai là toàn bộ vẫn nằm chặt trong họ TEM, và khoảng cách đến SHV-1, CTX-M-15, AmpC, OXA-48 tái hiện đúng cấu trúc lớp Ambler.
  > Ba là pipeline đạt độ chính xác **1.759/1.760** ca mô phỏng, đồng thời việc so sánh với gap affine giúp phát hiện và giải thích thấu đáo các ca biên như TEM-125.
  > Cuối cùng, nhóm xin nêu rõ giới hạn: độ tương đồng trình tự và điểm BLOSUM62 chỉ phản ánh mức bảo tồn tiến hóa, không tự chứng minh thay đổi hoạt tính enzyme hay mức độ kháng thuốc trên lâm sàng nếu thiếu thực nghiệm sinh học.
  > Xin cảm ơn thầy cô và các bạn đã lắng nghe, nhóm rất mong nhận được câu hỏi và góp ý ạ!"
