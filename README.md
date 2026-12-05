# Phân tích biến thể gene blaTEM kháng kháng sinh

Project cuối kì MAT3390-Nhập môn Tin sinh học (kì 1 năm 2026)

# 1. Mục tiêu:
Gene *bla*TEM-1 mã hóa enzyme B-lactamase khiến vi khuẩn kháng penicillin. Các biến thể (TEM-2,TEM-3,..) khác biến thể gốc TEM-1 ở vài nucleotide. Project cố gắng trả lời các câu hỏi sau:
1. Các biến thể của TEM-1 là đột biến gì ? (thay thế, chèn hay xóa?)
2. Protein từ đột biến gene có thay đổi nhiều không ?
3. Protein từ các biến thể có cùng họ B-lactamase TEM không ?
# 2. Dữ liệu:
Source: NCBI, lưu ở data/raw/
Mỗi biến thể có 3 file: 
- '.gb': record genbank đầy đủ 
- '_full.fasta': toàn bộ record (gồm cả vùng 2 bên gene)
- '_cds.fasta': đoạn mã hóa, input của pipeline
 
# 3. Cấu trúc thư mục:
```
bla-tem-variant-analysis/
├── README.md
├── requirements.txt
├── accessions.txt
├── data/
│   ├── raw/          dữ liệu gốc
│   └── clean/        dữ liệu normalized
├── src/              
├── tests/            
├── notebooks/        
├── results/          
├── docs/             
└── slides/           
```
# 4. Pipeline:
Tiền xử lí dữ liệu -> ORF, translate -> global alignment DNA -> gọi đột biến DNA -> phân loại theo codon -> gióng hàng protein -> đo mức thay đổi của protein -> đột biến mô phỏng-> phân tích họ protein -> kiểm thử + đánh giá
# 5. Ví dụ cụ thể
thêm sau
# 6. Khai báo sử dụng AI
- Cách trích nguồn paper theo tiêu chuẩn IEEE  
- Tìm các paper liên quan đến đề tài  
- Fix + giải thích lỗi sai ở code  
- Sinh code phần tests  
# 7. Tài liệu tham khảo
- Tài liệu của môn học
- Các paper tham khảo:   
[1] T. Palzkill, "Structural and Mechanistic Basis for Extended-Spectrum Drug-Resistance Mutations...," Front. Mol. Biosci., vol. 5, art. no. 16, Feb. 2018, doi: 10.3389/fmolb.2018.00016  (ý nghĩa từng thay thế aa trong TEM thực tế)

[2] M. L. M. Salverda, J. A. G. M. de Visser, and M. Barlow, "Natural evolution of TEM-1 β-lactamase: experimental reconstruction and clinical relevance," FEMS Microbiology Reviews, vol. 34, no. 6, pp. 1015–1036, Nov. 2010, doi: 10.1111/j.1574-6976.2010.00222.x. (nguyên nhân sinh biến thể, tại sao chỉ trình bày vài đột biến kháng thuốc)   

[3] S. Henikoff and J. G. Henikoff, "Amino acid substitution matrices from protein blocks," Proc. Natl. Acad. Sci. U.S.A., vol. 89, no. 22, pp. 10915–10919, Nov. 1992, doi: 10.1073/pnas.89.22.10915. (BLOSUM62)  

[4] R. P. Ambler et al., "A standard numbering scheme for the class A β-lactamases," Biochem. J., vol. 276, no. 1, pp. 269–270, May 1991, doi: 10.1042/bj2760269.(hệ đánh số Ambler)  

[5] R. R. Sokal and C. D. Michener, "A statistical method for evaluating systematic relationships," Univ. Kans. Sci. Bull., vol. 38, pt. 2, pp. 1409–1438, Mar. 1958. (dựng cây)  

[6]W. M. Fitch, "Toward defining the course of evolution: minimum change for a specific tree topology," Syst. Zool., vol. 20, no. 4, pp. 406–416, Dec. 1971, doi: 10.1093/sysbio/20.4.406.(parsimony)

