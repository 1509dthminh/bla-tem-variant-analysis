import csv
import re
from pathlib import Path

from Bio import SeqIO
from Bio.SeqFeature import ExactPosition
from fasta_io import read_fasta, normalize, validate


DNA_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

STOP_CODONS = {"TAA", "TAG", "TGA"}


def reverse_complement(sequence) -> str:
    validate(sequence)

    complement = {"A": "T", "T": "A", "C": "G", "G": "C"}
    result = []

    for base in sequence:
        result.append(complement[base])

    return "".join(result)[::-1]


def translate_codon(codon) -> str:
    if len(codon) != 3:
        raise ValueError("Codon must has exactly 3 nucleotide")

    validate(codon)
    return DNA_CODON_TABLE[codon]



def translate_dna(sequence, frame=0, stop_at_stop=False) -> str:
    validate(sequence)

    if frame not in (0,1,2):
        raise ValueError("Frame must be 0, 1 or 2")

    protein = []

    for i in range(frame, len(sequence) -2, 3):
        codon = sequence[i:i+3]
        aa = translate_codon(codon)

        if aa == "*" and stop_at_stop:
            break
        protein.append(aa)

    return "".join(protein)

def find_orfs_one_frame(sequence, frame=0) -> list[dict]:
    validate(sequence)

    if frame not in (0,1,2):
        raise ValueError("Frame must be 0, 1 or 2")

    orfs = []
    start = None

    for i in range(frame, len(sequence)-2, 3):
        codon = sequence[i:i+3]

        if start is None and codon == "ATG":
            start = i

        if start is not None and codon in STOP_CODONS:
            end = i +3
            protein = translate_dna(sequence[start:end], stop_at_stop = True,)

            orfs.append({
                "strand": "+",
                "frame": frame,
                "start": start,
                "end": end,
                "len_nt": end - start,
                "len_aa": len(protein),
                "protein": protein,
            })

            start = None

    return orfs


    
def find_orfs(sequence) -> list[dict]:
    reverse = reverse_complement(sequence)
    orfs = []

    for strand, dna in [("+", sequence), ("-", reverse)]:
        for frame in range(3):
            for orf in find_orfs_one_frame(dna, frame):
                orf['strand'] = strand

                # Quy tọa độ trên reverse complement về chuỗi gốc.
                if strand == "-":
                    start = len(sequence) - orf["end"]
                    end = len(sequence) - orf["start"]

                    orf["start"] = start
                    orf["end"] = end

                orfs.append(orf)

    return orfs

            

def select_longest_orf(orfs) -> dict:
    if not orfs:
        raise ValueError("Không tìm thấy ORF hoàn chỉnh")

    return max(orfs, key=lambda orf: orf["len_nt"]) #orf dài nhất xuất hiện đầu tiên

def annotated_location(gb_record):
    cds = [f for f in gb_record.features
           if f.type == "CDS" and "blaTEM" in f.qualifiers.get("gene", [])]
    if len(cds) != 1:
        raise ValueError("Need 1 CDS has gene=blaTEM")
    loc = cds[0].location
    return int(loc.start), int(loc.end), ("+" if loc.strand == 1 else "-")


def trim_to_annotated_start(orf, sequence, cds_start, cds_end, cds_strand):
    """Nếu ORF dài nhất bắt đầu ở ATG thượng nguồn (cùng khung, cùng stop với CDS annotation),
    cắt về ATG của CDS. Trường hợp khác giữ nguyên để check_annotation báo lệch."""
    if (orf["strand"] == "+" == cds_strand and orf["end"] == cds_end
            and orf["start"] < cds_start and (cds_start - orf["start"]) % 3 == 0):
        protein = translate_dna(sequence[cds_start:cds_end], stop_at_stop=True)
        out = dict(orf)
        out.update(start=cds_start, len_nt=cds_end - cds_start,
                   len_aa=len(protein), protein=protein,
                   trimmed_nt=cds_start - orf["start"])
        return out
    return orf

def check_annotation(orf, gb_record) -> dict:
    cds_features = [
        feature for feature in gb_record.features
        if feature.type == 'CDS'
        and 'blaTEM' in feature.qualifiers.get('gene', [])
    ]

    if len(cds_features) != 1:
        raise ValueError("Need 1 CDS has gene=blaTEM")

    cds = cds_features[0]
    location = cds.location

    if(
        location is None
        or len(location.parts) != 1
        or not isinstance(location.start, ExactPosition)
        or not isinstance(location.end, ExactPosition)
        or location.strand not in (1, -1)
    ):
        raise ValueError("Supports continuous CDS only, with precise coordinates")

    if(
        cds.qualifiers.get("codon_start", ["1"])[0] != "1"
        or cds.qualifiers.get("transl_table", ["1"])[0] != "11"
        or not str(cds.extract(gb_record.seq)).upper().startswith("ATG")
        or "transl_except" in cds.qualifiers
    ):
        raise ValueError("Only supports character set 11, codon_start=1, "
                         "start ATG, no translational exceptions")

    translations = cds.qualifiers.get("translation", [])
    if len(translations) != 1:
        raise ValueError("CDS needs 1 annotation translation")

    gb_protein = "".join(translations[0].split()).removesuffix("*")
    gb_strand = "+" if location.strand == 1 else "-"

    return {
        "matches_cds": (
            orf["start"] == int(location.start)
            and orf["end"] == int(location.end)
            and orf["strand"] == gb_strand
        ),
        "matches_protein": (
            orf["protein"].removesuffix("*") == gb_protein
        ),
    }
def write_results(records, results_dir) -> None:
    results_dir = Path(results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)

    columns = [
        "name", "strand", "frame", "start", "end",
        "length_nt", "length_aa", "matches_cds",
    ]

    csv_path = results_dir / "orf_summary.csv"

    with csv_path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=columns)
        writer.writeheader()

        for record in records:
            writer.writerow({
                "name": record["name"],
                "strand": record["strand"],
                "frame": record["frame"],
                "start": record["start"],
                "end": record["end"],
                "length_nt": record["len_nt"],
                "length_aa": record["len_aa"],
                "matches_cds": record["matches_cds"],
            })

    fasta_path = results_dir / "proteins.fasta"

    with fasta_path.open("w", encoding="utf-8") as file:
        for record in records:
            file.write(f">{record['name']}\n{record['protein']}\n")



def _extract_gb_tem_name(gb_path: Path) -> str:
    match = re.search(r"(?:^|_)(TEM-[A-Za-z0-9-]+)$", gb_path.stem)
    if not match:
        raise ValueError(f"{gb_path}: không tìm thấy tên biến thể TEM- trong tên file")
    return match.group(1)


def _variant_sort_key(name: str) -> tuple[int, str]:
    match = re.search(r"(\d+)", name)
    return (int(match.group(1)), name) if match else (10**9, name)


def main(project_dir=None):
    if project_dir is None:
        project_dir = Path(__file__).resolve().parent.parent

    project_dir = Path(project_dir)
    gb_dir = project_dir / "data" / "raw" / "gb"
    full_genes_dir = project_dir / "data" / "raw" / "full_genes"
    gb_paths = sorted(gb_dir.glob("*.gb"))

    if not gb_paths:
        raise FileNotFoundError(f"Không tìm thấy GenBank trong {gb_dir}")

    fasta_by_stem = {p.stem: p for p in full_genes_dir.glob("*.fasta")}
    paired_inputs = sorted(
        ((_extract_gb_tem_name(p), p) for p in gb_paths),
        key=lambda item: _variant_sort_key(item[0]),
    )

    records = []

    for name, gb_path in paired_inputs:
        gb_record = SeqIO.read(gb_path, "genbank")
        fasta_path = (
            fasta_by_stem.get(f"{name}_full")
            or fasta_by_stem.get(gb_record.id.replace(".", "_"))
        )
        if fasta_path is None:
            raise FileNotFoundError(
                f"{name}: không tìm thấy FASTA đầy đủ trong {full_genes_dir}"
            )

        _, sequence = read_fasta(fasta_path)
        sequence = normalize(sequence)
        try:
            validate(sequence)
        except ValueError as exc:
            print(f"{name}: skipped - {exc}")
            continue

        if sequence != str(gb_record.seq).upper():
            raise ValueError(
                f"{name}: FASTA đầy đủ không khớp GenBank"
            )

        orfs = find_orfs(sequence)

        if not orfs:
            raise ValueError(
                f"{name}: không tìm thấy ORF hoàn chỉnh"
            )

        best_orf = select_longest_orf(orfs)
        cs, ce, cstrand = annotated_location(gb_record)
        before = best_orf["len_aa"]
        best_orf = trim_to_annotated_start(best_orf, sequence, cs, ce, cstrand)
        if best_orf["len_aa"] != before:
            print(f"{name}: ORF dài nhất bắt đầu thượng nguồn "
                  f"(+{before - best_orf['len_aa']} aa), đã cắt về ATG của CDS annotation")
        checks = check_annotation(best_orf, gb_record)

        record = {"name": name, **best_orf, **checks}
        records.append(record)

        print(
            f"{name}: strand={record['strand']}, "
            f"frame={record['frame']}, "
            f"[{record['start']}, {record['end']}), "
            f"{record['len_nt']} nt, {record['len_aa']} aa | "
            f"matches_cds={record['matches_cds']}, "
            f"matches_protein={record['matches_protein']}"
        )

        if not all(checks.values()):
            print(
                f"Cảnh báo {name}: "
                "ORF hoặc protein không khớp annotation"
            )

    write_results(records, project_dir / "results")


if __name__ == "__main__":
    main()
    