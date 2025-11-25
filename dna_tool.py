import pandas as pd 
from Bio import SeqIO
import re

class DNAAnalyzer:
    def __init__(self, filepath):
        self.filepath = "sample.fasta"
        self.results = []
    
    def calculate_gc_content(self, sequence):
        seq_str = str(sequence).upper()
        g_count = seq_str.count('G')
        c_count = seq_str.count('C')
        gc_content = (g_count + c_count) / len(seq_str) * 100
        return round(gc_content, 2)
    
    def find_motif(self, sequence, motif):
        """Tìm vị trí xuất hiện của một motif (mẫu DNA)"""
        seq_str = str(sequence).upper()
        # Tìm tất cả vị trí bắt đầu của motif
        positions = [m.start() for m in re.finditer(f'(?={motif})', seq_str)]
        return positions if positions else "Not Found"
    
    def process_file(self, target_motif="ATG"):
        """Hàm chính: Đọc file, xử lý từng chuỗi và lưu vào DataFrame"""
        try:
            # Dùng Biopython để parse file FASTA
            for record in SeqIO.parse(self.filepath, "fasta"):
                
                # 1. Tính GC Content
                gc = self.calculate_gc_content(record.seq)
                
                # 2. Tìm Motif (Mặc định tìm mã mở đầu ATG)
                motif_locs = self.find_motif(record.seq, target_motif)
                
                # 3. Lưu thông tin vào list
                self.results.append({
                    "Sequence_ID": record.id,
                    "Length": len(record.seq),
                    "GC_Content (%)": gc,
                    f"Motif_Positions ({target_motif})": str(motif_locs)
                })
            
            print(f"Đã xử lý xong {len(self.results)} chuỗi DNA.")
            return True
            
        except FileNotFoundError:
            print("Lỗi: Không tìm thấy file!")
            return False

    def save_to_csv(self, output_filename="dna_analysis.csv"):
        """Xuất kết quả ra file CSV dùng Pandas"""
        if not self.results:
            print("Chưa có dữ liệu để lưu!")
            return
        
        df = pd.DataFrame(self.results)
        df.to_csv(output_filename, index=False)
        print(f"Kết quả đã được lưu vào: {output_filename}")
        
        # In thử 5 dòng đầu ra màn hình để xem
        print("\n--- PREVIEW KẾT QUẢ ---")
        print(df.head())

# --- CHẠY CHƯƠNG TRÌNH ---
if __name__ == "__main__":
    # 1. Nhập file đầu vào
    input_file = "sample.fasta" 
    
    # 2. Khởi tạo công cụ
    analyzer = DNAAnalyzer(input_file)
    
    # 3. Chạy phân tích (Ví dụ tìm motif 'TATA' hoặc 'CGCG')
    target_motif = "CGCG" 
    if analyzer.process_file(target_motif):
        analyzer.save_to_csv()

    