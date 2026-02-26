# 단백질 변이 분석 API 사용 설명서

이 문서는 `Protein Variation Analysis API`의 설치, 실행, 그리고 사용법을 안내합니다. 본 프로그램은 DNA 염기서열의 변이가 실제 단백질의 물리화학적 특성과 기능에 어떤 영향을 미치는지 분석하는 통합 파이프라인입니다.

## 1. 사용법

### 1단계: 파이썬 환경 설정 및 라이브러리 설치

API 서버를 실행하기 위해 필요한 파이썬 라이브러리들을 설치합니다. (PyTorch 및 Transformers 라이브러리가 포함되어 있어 설치에 시간이 소요될 수 있습니다.)

```bash
# 1. 파이썬 가상환경 생성 및 활성화
conda create -n "protein_env" python=3.10
conda activate protein_env

# 2. 필요한 라이브러리 설치
pip install -r requirements.txt
```

### 2단계: API 서버 실행

아래 명령어를 사용하여 FastAPI 기반의 API 서버를 실행합니다.

```bash
# uvicorn을 사용하여 main.py에 정의된 FastAPI 앱을 실행합니다.
python main.py
# 또는
uvicorn main:app --reload
```

서버가 실행되면 로컬 모델(ESM-2)을 로드하는 과정이 진행됩니다. 로드가 완료되면 다음 주소에서 인터랙티브 문서를 확인할 수 있습니다: `http://127.0.0.1:8000/docs`

---

## 2. 전체 프로그램 흐름 및 생물학적 의미

본 프로그램은 **유전적 변이(Genotype)**가 **단백질의 구조적/기능적 변화(Phenotype)**로 이어지는 과정을 데이터 과학적으로 분석합니다.

### 2.1. 분석 파이프라인 (Workflow)

1.  **염기서열 번역 (Translation)**: 입력받은 야생형(WT)과 변이(Mutant) DNA 서열을 표준 유전 코드를 사용하여 아미노산 서열로 번역합니다.
2.  **변이 지점 식별 (Variation Discovery)**: 두 아미노산 서열을 비교하여 첫 번째로 발생하는 치환 변이(Substitution)를 찾아냅니다. (예: 33번째 아미노산 Threonine이 Alanine으로 바뀐 경우 `T33A`)
3.  **물리화학적 특성 분석 (Physicochemical Analysis)**: `BioPython`을 사용하여 단백질의 분자량, 등전점(pI), 불안정 지수(Instability Index), 지방족 지수(Aliphatic Index), 친수성 지수(GRAVY) 등을 계산하고 변이 전후의 차이(`delta`)를 측정합니다.
4.  **기능적 영향 예측 (Functional Prediction)**: Meta AI의 **ESM-2 (Evolutionary Scale Modeling)** 언어 모델을 사용하여 해당 변이가 단백질 기능에 얼마나 치명적인지 예측합니다.

### 2.2. 기술적 구현 및 생물학적 의미

#### ESM-2 (Local AI Model) - `skills/ppved_predictor.py`
*   **구현**: 외부 서버(PPVED 등)에 의존하지 않고, 로컬 환경에서 HuggingFace의 `transformers` 라이브러리를 통해 **ESM-2 (8M parameters)** 모델을 직접 구동합니다.
*   **LLR (Log Likelihood Ratio) 점수**: 모델은 수억 개의 단백질 서열을 학습하여 각 위치에 어떤 아미노산이 오는 것이 '자연스러운지' 알고 있습니다. 
    *   **LLR Score = log(P_mutant) - log(P_wt)**
    *   점수가 **낮을수록 (음수 값이 클수록)**, 변이된 아미노산이 진화적으로 부적절하며 단백질 구조나 기능에 **해로울(Deleterious)** 가능성이 높음을 의미합니다.
*   **생물학적 의미**: 실험 없이도 AI를 통해 변이가 질병을 유발하거나 단백질의 활성을 저해할지 미리 스크리닝할 수 있습니다.

#### BioPython Analysis - `skills/protein_analyzer.py`
*   **구현**: 로컬 BioPython 라이브러리를 활용하여 단백질의 기본 속성을 계산합니다.
*   **생물학적 의미**: 
    *   **Instability Index**: 단백질이 세포 내에서 얼마나 빨리 분해될지 예측합니다.
    *   **GRAVY Score**: 단백질의 소수성 정도를 나타내며, 막 단백질(Membrane Protein) 여부나 용해도를 판단하는 지표가 됩니다.

### 2.3. 프로젝트 구조

-   **`main.py`**: API 엔드포인트를 제공하고 전체 분석 로직을 조율하는 컨트롤러입니다.
-   **`skills/protein_analyzer.py`**: 단백질 수치 분석 스킬을 담당합니다.
-   **`skills/ppved_predictor.py`**: ESM-2 AI 모델을 이용한 기능 예측 스킬을 담당합니다. (파일 이름은 유지하되 내부는 최신 AI 모델로 구현됨)
-   **`requirements.txt`**: 프로젝트 실행에 필요한 종속성 목록입니다.

---

## 3. 결과 해석 가이드

API 응답 중 `functional_prediction` 섹션의 점수를 다음과 같이 해석할 수 있습니다:

-   **-2.0 이하**: **Deleterious (해로움)** - 단백질의 기능이 상실되거나 변형될 확률이 매우 높습니다.
-   **-0.5 ~ -2.0**: **Probably Deleterious (약간 해로움)** - 기능에 영향이 있을 가능성이 큽니다.
-   **-0.5 이상**: **Neutral (영향 없음)** - 단백질 기능에 큰 변화를 주지 않는 중립적인 변이일 가능성이 높습니다.
