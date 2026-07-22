package peptide

import (
	"errors"
	"fmt"
	"math"
	"strings"
)

// AminoAcidProperties stores molecular data for a standard amino acid.
type AminoAcidProperties struct {
	Name       string
	Code       string
	ThreeCode  string
	MW         float64
	pKa_COOH   float64
	pKa_NH3    float64
	pKa_R      float64
	Charge     float64 // net charge at pH 7.4
}

// Standard amino acid molecular weights (g/mol) for the free amino acid.
// These are the residue weights minus water for peptide bond formation.
var AminoAcids = map[string]AminoAcidProperties{
	"G": {Name: "Glycine", Code: "G", ThreeCode: "Gly", MW: 75.03, pKa_COOH: 2.34, pKa_NH3: 9.60, pKa_R: 0, Charge: 0},
	"A": {Name: "Alanine", Code: "A", ThreeCode: "Ala", MW: 89.09, pKa_COOH: 2.34, pKa_NH3: 9.69, pKa_R: 0, Charge: 0},
	"V": {Name: "Valine", Code: "V", ThreeCode: "Val", MW: 117.15, pKa_COOH: 2.32, pKa_NH3: 9.62, pKa_R: 0, Charge: 0},
	"L": {Name: "Leucine", Code: "L", ThreeCode: "Leu", MW: 131.17, pKa_COOH: 2.36, pKa_NH3: 9.60, pKa_R: 0, Charge: 0},
	"I": {Name: "Isoleucine", Code: "I", ThreeCode: "Ile", MW: 131.17, pKa_COOH: 2.36, pKa_NH3: 9.68, pKa_R: 0, Charge: 0},
	"P": {Name: "Proline", Code: "P", ThreeCode: "Pro", MW: 115.13, pKa_COOH: 1.99, pKa_NH3: 10.96, pKa_R: 0, Charge: 0},
	"F": {Name: "Phenylalanine", Code: "F", ThreeCode: "Phe", MW: 165.19, pKa_COOH: 1.83, pKa_NH3: 9.13, pKa_R: 0, Charge: 0},
	"W": {Name: "Tryptophan", Code: "W", ThreeCode: "Trp", MW: 204.23, pKa_COOH: 2.38, pKa_NH3: 9.39, pKa_R: 0, Charge: 0},
	"M": {Name: "Methionine", Code: "M", ThreeCode: "Met", MW: 149.21, pKa_COOH: 2.28, pKa_NH3: 9.21, pKa_R: 0, Charge: 0},
	"S": {Name: "Serine", Code: "S", ThreeCode: "Ser", MW: 105.09, pKa_COOH: 2.21, pKa_NH3: 9.15, pKa_R: 13.0, Charge: 0},
	"T": {Name: "Threonine", Code: "T", ThreeCode: "Thr", MW: 119.12, pKa_COOH: 2.11, pKa_NH3: 9.62, pKa_R: 13.0, Charge: 0},
	"C": {Name: "Cysteine", Code: "C", ThreeCode: "Cys", MW: 121.16, pKa_COOH: 1.96, pKa_NH3: 10.28, pKa_R: 8.18, Charge: 0},
	"Y": {Name: "Tyrosine", Code: "Y", ThreeCode: "Tyr", MW: 181.19, pKa_COOH: 2.20, pKa_NH3: 9.11, pKa_R: 10.07, Charge: 0},
	"N": {Name: "Asparagine", Code: "N", ThreeCode: "Asn", MW: 132.12, pKa_COOH: 2.02, pKa_NH3: 8.80, pKa_R: 0, Charge: 0},
	"Q": {Name: "Glutamine", Code: "Q", ThreeCode: "Gln", MW: 146.15, pKa_COOH: 2.17, pKa_NH3: 9.13, pKa_R: 0, Charge: 0},
	"D": {Name: "Aspartic Acid", Code: "D", ThreeCode: "Asp", MW: 133.10, pKa_COOH: 1.88, pKa_NH3: 9.60, pKa_R: 3.65, Charge: -1},
	"E": {Name: "Glutamic Acid", Code: "E", ThreeCode: "Glu", MW: 147.13, pKa_COOH: 2.19, pKa_NH3: 9.67, pKa_R: 4.25, Charge: -1},
	"K": {Name: "Lysine", Code: "K", ThreeCode: "Lys", MW: 146.19, pKa_COOH: 2.18, pKa_NH3: 8.95, pKa_R: 10.53, Charge: 1},
	"R": {Name: "Arginine", Code: "R", ThreeCode: "Arg", MW: 174.20, pKa_COOH: 2.17, pKa_NH3: 9.04, pKa_R: 12.48, Charge: 1},
	"H": {Name: "Histidine", Code: "H", ThreeCode: "His", MW: 155.16, pKa_COOH: 1.82, pKa_NH3: 9.17, pKa_R: 6.00, Charge: 0.5},
}

// Water molecule weight for dehydration during peptide bond formation.
const WaterMW float64 = 18.015

// CalculateMolecularWeight computes the molecular weight of a peptide sequence.
// The sequence can be provided as a single-letter code string (e.g., "GSSSSFSK").
// Non-standard characters are silently ignored.
//
// The formula used:
//
//	MW = sum(residue_MWs) - (n-1) * Water_MW
//
// where n is the number of amino acid residues. Each peptide bond formation
// releases one water molecule (18.015 Da).
func CalculateMolecularWeight(sequence string) (float64, error) {
	seq := strings.ToUpper(strings.TrimSpace(sequence))
	if len(seq) == 0 {
		return 0, errors.New("empty sequence")
	}

	var totalMW float64
	residueCount := 0

	for i, ch := range seq {
		aa, ok := AminoAcids[string(ch)]
		if !ok {
			return 0, fmt.Errorf("unknown amino acid at position %d: %c", i+1, ch)
		}
		totalMW += aa.MW
		residueCount++
	}

	if residueCount < 2 {
		return 0, errors.New("sequence must contain at least 2 amino acids")
	}

	// Subtract water for each peptide bond (n-1 bonds in a linear peptide)
	mw := totalMW - float64(residueCount-1)*WaterMW
	return math.Round(mw*1000) / 1000, nil
}

// CalculateMolecularWeightFromThreeCode computes MW from three-letter codes.
// Example: CalculateMolecularWeightFromThreeCode([]string{"Gly", "Ser", "Ser"})
func CalculateMolecularWeightFromThreeCode(codes []string) (float64, error) {
	if len(codes) == 0 {
		return 0, errors.New("empty sequence")
	}

	var totalMW float64
	threeToSingle := map[string]string{
		"Gly": "G", "Ala": "A", "Val": "V", "Leu": "L", "Ile": "I",
		"Pro": "P", "Phe": "F", "Trp": "W", "Met": "M", "Ser": "S",
		"Thr": "T", "Cys": "C", "Tyr": "Y", "Asn": "N", "Gln": "Q",
		"Asp": "D", "Glu": "E", "Lys": "K", "Arg": "R", "His": "H",
	}

	for i, code := range codes {
		single, ok := threeToSingle[code]
		if !ok {
			return 0, fmt.Errorf("unknown three-letter code at position %d: %s", i+1, code)
		}
		aa := AminoAcids[single]
		totalMW += aa.MW
	}

	mw := totalMW - float64(len(codes)-1)*WaterMW
	return math.Round(mw*1000) / 1000, nil
}

// CalculateNetCharge estimates the net charge of a peptide at a given pH.
// Uses Henderson-Hasselbalch for ionizable side chains plus N-terminus and C-terminus.
func CalculateNetCharge(sequence string, pH float64) (float64, error) {
	seq := strings.ToUpper(strings.TrimSpace(sequence))
	if len(seq) == 0 {
		return 0, errors.New("empty sequence")
	}

	var charge float64

	for _, ch := range seq {
		aa, ok := AminoAcids[string(ch)]
		if !ok {
			return 0, fmt.Errorf("unknown amino acid: %c", ch)
		}

		if aa.pKa_R > 0 {
			// Henderson-Hasselbalch for ionizable side chain
			charge += aa.Charge / (1 + math.Pow(10, pH-aa.pKa_R))
		}
	}

	// N-terminus contributes positive charge
	firstAA, ok := AminoAcids[string(seq[0])]
	if ok {
		charge += 1.0 / (1 + math.Pow(10, pH-firstAA.pKa_NH3))
	}

	// C-terminus contributes negative charge
	lastAA, ok := AminoAcids[string(seq[len(seq)-1])]
	if ok {
		charge += -1.0 / (1 + math.Pow(10, lastAA.pKa_COOH-pH))
	}

	return math.Round(charge*1000) / 1000, nil
}

// Composition returns the amino acid composition of a sequence.
func Composition(sequence string) (map[string]int, error) {
	seq := strings.ToUpper(strings.TrimSpace(sequence))
	if len(seq) == 0 {
		return nil, errors.New("empty sequence")
	}

	comp := make(map[string]int)
	for i, ch := range seq {
		aa, ok := AminoAcids[string(ch)]
		if !ok {
			return nil, fmt.Errorf("unknown amino acid at position %d: %c", i+1, ch)
		}
		comp[aa.ThreeCode]++
	}
	return comp, nil
}
