import torch
from transformers import AutoTokenizer, AutoModelForMaskedLM
import math

# Meta의 ESM-2 모델 (가벼운 버전: 8M 파라미터)
# 더 높은 정확도를 원하면 "facebook/esm2_t33_650M_UR50D"로 바꾸세요 (용량 큼)
MODEL_NAME = "facebook/esm2_t6_8M_UR50D"

print(f"[*] Loading AI Model ({MODEL_NAME})...")
tokenizer = AutoTokenizer.from_pretrained(MODEL_NAME)
model = AutoModelForMaskedLM.from_pretrained(MODEL_NAME)
print("[*] Model Loaded!")

def predict_effect(protein_sequence: str, variation: str) -> dict:
    """
    Meta ESM-2 모델을 사용하여 변이의 영향력(LLR Score)을 예측합니다.
    점수가 낮을수록(음수) 단백질에 해로울(Deleterious) 확률이 높습니다.
    """
    # 1. 입력 검증
    if len(protein_sequence) > 1022:
        return {"error": "Sequence too long for this model (Max 1022 AA)."}

    # 2. 변이 정보 파싱 (예: T33A)
    import re
    match = re.match(r"([A-Za-z])(\d+)([A-Za-z])", variation)
    if not match:
        return {"error": "Invalid variation format."}
    
    wt_aa, pos_str, mut_aa = match.groups()
    pos = int(pos_str) - 1  # 0-based index

    # 검증: 실제 서열과 일치하는지
    if pos >= len(protein_sequence) or protein_sequence[pos] != wt_aa:
        return {"error": f"Mismatch: Sequence has '{protein_sequence[pos]}' at {pos+1}, but variation says '{wt_aa}'"}

    # 3. 모델 추론
    inputs = tokenizer(protein_sequence, return_tensors="pt")
    with torch.no_grad():
        logits = model(**inputs).logits

    # 4. 점수 계산 (Log Likelihood Ratio)
    # 해당 위치(pos)에서 WT와 Mutant의 확률 차이를 계산
    # (Token index는 [CLS] 때문에 pos + 1)
    token_index = pos + 1
    
    # 각 아미노산의 토큰 ID 찾기
    wt_id = tokenizer.convert_tokens_to_ids(wt_aa)
    mut_id = tokenizer.convert_tokens_to_ids(mut_aa)

    # 확률값 가져오기
    probs = torch.nn.functional.softmax(logits[0, token_index], dim=0)
    score_wt = math.log(probs[wt_id].item() + 1e-9)
    score_mut = math.log(probs[mut_id].item() + 1e-9)

    # LLR 점수 (음수일수록 Mutant가 자연스럽지 않음 -> 병원성 높음)
    llr_score = score_mut - score_wt

    # 해석 가이드
    prediction = "Neutral (영향 없음)"
    if llr_score < -2.0:
        prediction = "Deleterious (해로움/기능저하)"
    elif llr_score < -0.5:
        prediction = "Probably Deleterious (약간 해로움)"

    return {
        "tool": "ESM-2 (Local AI)",
        "variation": variation,
        "score": round(llr_score, 4),
        "prediction": prediction,
        "interpretation": "점수가 낮을수록(-2.0 이하) 단백질 기능에 악영향을 줍니다."
    }

if __name__ == "__main__":
    # 테스트 (식물 단백질)
    seq = "MAGIVTEPWSVAENGNPSITAKGSSRELRLGRTAHNMSSSSLRKKSDLRVIQKVPYKGLKDFLSNLQEVILGTKLAILFPAIPAAIICTYCGVSQPWIFGLSLLGLTPLAERVSFLTEQLAFYTGPTLGGLLNATCGNATELIIAILALTNNKVAVVKYSLLGSILSNLLLVLGTSLFCGGIANIRREQRFDRKQADVNFLLLLGFLCHLLPLLVGYLKNGEASAAVLSDMQLSISRGFSIVMLISYIAYLVFQLWTHRQLFDAQEQEDEYDDDVEQETAVISFWSGFAWLVGMTLVIALLSEYVVATIEESDKWNLSVSFISIILLPIVGNAAEHAGAVIFAFKNKLDISLGVALGSATQIGLFVVPLTIIVAWILGINMDLNFGPLETGCLAVSIIITAFTLQDGSSHYMKGLVLLLCYFIIAICFFVDKLPQKQNAIHLGHQAMNNVVTATGGGVFSS"
    
    # T -> A (T33A)
    print(predict_effect(seq, "T33A"))