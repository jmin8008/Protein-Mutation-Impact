from fastapi import FastAPI, HTTPException
from pydantic import BaseModel
from Bio.Seq import Seq
from Bio.Data import CodonTable

# Import the skill functions
from skills.protein_analyzer import analyze_properties
from skills.ppved_predictor import predict_effect

# Initialize FastAPI app
app = FastAPI(
    title="Protein Variation Analysis API",
    description="An API to analyze the effect of nucleotide sequence variations on protein properties and function.",
    version="1.0.0",
)

# --- Pydantic Models for API Input/Output ---

class NucleotideInput(BaseModel):
    wt_sequence: str
    mutant_sequence: str
    
    class Config:
        json_schema_extra = {
            "example": {
                "wt_sequence": "ATGAGTGAAGAAGGAGAAATAACCACTTTACTGCACTCACGGAGAAGTTCAATCTTCCACCAGGAAATTATAAGAAACCAAAGCTGCTATATTGTTCCAATGGAGGACACTTTCTGCGAATTCTGCCAGATGGAACCGTTGATGGAACGCGCGATAGTGATCAGCATATTCAGTTGCAGCTCTCCGCGGAGAGTGTGGGCGAAGTGTATATTAAAAGCACGGAAACCGGGCAGTATTTGGCGATGGACACGTCTGGACTTCTATATGGCTCTCAGACGCCATCTGAAGAGTGTTTGTTCCTGGAAAGGTTAGAAGAGAATCACTATAACACGTATACATCAAAGAAACATGCAAAAAACTGGTTCGTTGGTCTGAAAAAAAATGGCTCAAAAAAGACATCACCGGATGAACAA",
                "mutant_sequence": "ATGAGTGAAGAAGGAGAAATAACCACTTTACTGCACTCACGGAGAAGTTCAATCTTCCACCAGGAAATTATAAGAAACCAAAGCTGCTATATTGTTCCAATGGAGGACACTTTCTGCGAATTCTGCCAGATGGAACCGTTGATGGAACGCGCGATAGTGATCAGCATATTCAGTTGCAGCTCTCCGCGGAGAGTGTGGGCGAAGTGTATATTAAAAGCACGGAAACCGGGCAGTATTTGGCGATGGACACGTCTGGACTTCTATATGGCTCTCAGACGCCATCTGAAGAGTGTTTGTTCCTGGAAAGGTTAGAAGAGAATCACTATAACACGTATACATCAAAGAAACATGCAAAAAACTGGTTCGTTGGTCTGAAAAAAAATGGCTCAAAAAAGACATCACCGGATTTC"
            }
        }

# --- Helper Functions (Bridge Logic) ---

def find_first_amino_acid_variation(wt_prot: str, mutant_prot: str) -> str | None:
    """
    Compares two protein sequences and finds the first amino acid substitution.
    Returns the variation in 'A123B' format (e.g., 'V600E').
    """
    for i, (wt_aa, mut_aa) in enumerate(zip(wt_prot, mutant_prot)):
        if wt_aa != mut_aa:
            return f"{wt_aa}{i + 1}{mut_aa}"
    return None

def translate_sequence(dna_sequence: str) -> str:
    """Translates a DNA sequence to a protein sequence."""
    # Make sure the sequence is a multiple of 3
    remainder = len(dna_sequence) % 3
    if remainder != 0:
        dna_sequence = dna_sequence[:-remainder]
    
    if len(dna_sequence) < 3:
        return ""
        
    return str(Seq(dna_sequence).translate(to_stop=True))

# --- API Endpoint ---

@app.get("/")
def read_root():
    return {"message": "Welcome to the Protein Variation Analysis API. Go to /docs for documentation."}

@app.post("/analyze_variation", summary="Analyze Variation between two Nucleotide Sequences")
def run_analysis_pipeline(data: NucleotideInput):
    """
    This endpoint implements the full analysis pipeline:
    1.  Translates Wild-Type (WT) and Mutant nucleotide sequences.
    2.  Identifies the amino acid variation.
    3.  Analyzes physicochemical property changes using a local BioPython module.
    4.  Predicts the functional impact of the variation using a local ESM-2 AI model.
    """
    # --- Bridge Logic 1: Translation and Variation Identification ---
    
    wt_protein = translate_sequence(data.wt_sequence)
    mutant_protein = translate_sequence(data.mutant_sequence)

    if not wt_protein or not mutant_protein:
        raise HTTPException(status_code=400, detail="Failed to translate one or both sequences. Please provide valid DNA sequences.")

    variation = find_first_amino_acid_variation(wt_protein, mutant_protein)
    if not variation:
        return {"message": "No amino acid variation found between the translated sequences."}

    # --- Skill Calls ---

    # Skill 1 & 2: Analyze physicochemical properties for both proteins
    wt_properties = analyze_properties(wt_protein)
    mutant_properties = analyze_properties(mutant_protein)

    # Skill 3: Predict functional effect using local ESM-2 AI model
    ppved_result = predict_effect(wt_protein, variation)
    
    if wt_properties.get("error") or mutant_properties.get("error"):
        raise HTTPException(status_code=500, detail=f"Protein analysis failed. WT Error: {wt_properties.get('error')}, Mutant Error: {mutant_properties.get('error')}")
    
    # --- Bridge Logic 2: Result Synthesis ---
    
    property_comparison = {}
    for key in wt_properties:
        if isinstance(wt_properties[key], (int, float)):
            delta = round(mutant_properties[key] - wt_properties[key], 4)
            property_comparison[key] = {
                "wt": wt_properties[key],
                "mutant": mutant_properties[key],
                "delta": delta,
            }

    # Assemble the final report
    final_report = {
        "sequence_info": {
            "amino_acid_variation": variation
        },
        "property_comparison": property_comparison,
        "functional_prediction": ppved_result,
        "raw_properties": {
            "wt": wt_properties,
            "mutant": mutant_properties
        }
    }

    return final_report

if __name__ == "__main__":
    import uvicorn
    print("Starting the Protein Variation Analysis API server...")
    print("Access the interactive docs at http://127.0.0.1:8000/docs")
    uvicorn.run(app, host="127.0.0.1", port=8000)
