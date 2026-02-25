from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.Seq import Seq

def calculate_aliphatic_index(analysed_protein):
    """
    Aliphatic Index를 수동으로 계산하는 함수
    Formula: X(Ala) + 2.9 * X(Val) + 3.9 * (X(Ile) + X(Leu))
    """
    # get_amino_acids_percent()는 각 아미노산의 비율(0.0 ~ 1.0)을 반환합니다.
    aa_percent = analysed_protein.get_amino_acids_percent()
    
    # 딕셔너리에서 값 가져오기 (없으면 0)
    A = aa_percent.get('A', 0.0)
    V = aa_percent.get('V', 0.0)
    I = aa_percent.get('I', 0.0)
    L = aa_percent.get('L', 0.0)

    # 공식 적용 (보통 100을 곱해서 지수로 표현)
    ai = (A + 2.9 * V + 3.9 * (I + L)) * 100
    return ai

def analyze_properties(protein_sequence: str) -> dict:
    """
    Calculates the physicochemical properties of a protein sequence using BioPython.
    """
    if not protein_sequence or "*" in protein_sequence[:-1]:
        return {
            "error": "Invalid protein sequence or contains internal stop codons."
        }

    if protein_sequence.endswith("*"):
        protein_sequence = protein_sequence[:-1]

    try:
        analysed_protein = ProteinAnalysis(protein_sequence)

        # Aliphatic Index 수동 계산 호출
        aliphatic_idx = calculate_aliphatic_index(analysed_protein)

        properties = {
            "molecular_weight": round(analysed_protein.molecular_weight(), 4),
            "theoretical_pi": round(analysed_protein.isoelectric_point(), 4),
            "amino_acid_composition": analysed_protein.count_amino_acids(),
            "instability_index": round(analysed_protein.instability_index(), 4),
            "aliphatic_index": round(aliphatic_idx, 4), # 수정된 부분
            "gravy_score": round(analysed_protein.gravy(), 4),
        }
        return properties
    except (ValueError, TypeError, Exception) as e:
        # 포괄적인 예외 처리를 위해 Exception 추가
        return {"error": f"BioPython analysis failed: {str(e)}"}

if __name__ == '__main__':
    test_sequence_wt = "MAEGEITTFTALTEKFNLPPGNYKKPKLLYCSNGGHFLRILPDGTVDGTRDRSDQHIQLQLSAESVGEVYIKSTETGQYLAMDTSGLLYGSQTPSEECLFLERLEENHYNTYTSKKHAKNWFVGLKKNGSKKTSPDEQ"
    wt_properties = analyze_properties(test_sequence_wt)
    print("Wild-Type Properties:")
    print(wt_properties)