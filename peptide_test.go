package peptide

import (
	"math"
	"testing"
)

func TestCalculateMolecularWeight(t *testing.T) {
	tests := []struct {
		name     string
		seq      string
		expected float64
		wantErr  bool
	}{
		{
			name:     "GSSSSFSK (oxytocin fragment)",
			seq:      "GSSSSFSK",
			expected: 759.837,
			wantErr:  false,
		},
		{
			name:     "GG (dipeptide)",
			seq:      "GG",
			expected: 132.12,
			wantErr:  false,
		},
		{
			name:     "AAA (tripeptide)",
			seq:      "AAA",
			expected: 231.266,
			wantErr:  false,
		},
		{
			name:     "Cys-Gly-Gly (tri)",
			seq:      "CGG",
			expected: 219.232,
			wantErr:  false,
		},
		{
			name:     "lowercase input",
			seq:      "gssssfsk",
			expected: 759.837,
			wantErr:  false,
		},
		{
			name:     "whitespace trimmed",
			seq:      "  GSSSSFSK  ",
			expected: 759.837,
			wantErr:  false,
		},
		{
			name:     "single amino acid",
			seq:      "G",
			expected: 0,
			wantErr:  true,
		},
		{
			name:     "empty string",
			seq:      "",
			expected: 0,
			wantErr:  true,
		},
		{
			name:     "unknown character",
			seq:      "GXG",
			expected: 0,
			wantErr:  true,
		},
		{
			name:     "bradykinin RPPGFSPFR",
			seq:      "RPPGFSPFR",
			expected: 1060.208,
			wantErr:  false,
		},
		{
			name:     "angiotensin II DRVYIHPF",
			seq:      "DRVYIHPF",
			expected: 1046.188,
			wantErr:  false,
		},
		{
			name:     "glutathione GSH (Cys-Glu-Gly)",
			seq:      "CEG",
			expected: 263.274,
			wantErr:  false,
		},
		{
			name:     "all different residues",
			seq:      "ARNDCQEGHILKMFPSTWYV",
			expected: 2307.579,
			wantErr:  false,
		},
		{
			name:     "long sequence 50 aa",
			seq:      "GSSSSFSKGSSSSFSKGSSSSFSKGSSSSFSKGSSSSFSKGSSSSFSK",
			expected: 4486.076,
			wantErr:  false,
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			got, err := CalculateMolecularWeight(tt.seq)
			if (err != nil) != tt.wantErr {
				t.Errorf("CalculateMolecularWeight(%q) error = %v, wantErr %v", tt.seq, err, tt.wantErr)
				return
			}
			if !tt.wantErr {
				if math.Abs(got-tt.expected) > 0.01 {
					t.Errorf("CalculateMolecularWeight(%q) = %f, want %f (diff: %f)", tt.seq, got, tt.expected, math.Abs(got-tt.expected))
				}
			}
		})
	}
}

func TestCalculateMolecularWeightFromThreeCode(t *testing.T) {
	tests := []struct {
		name     string
		codes    []string
		expected float64
		wantErr  bool
	}{
		{
			name:     "Gly-Ser-Ser",
			codes:    []string{"Gly", "Ser", "Ser"},
			expected: 221.214,
			wantErr:  false,
		},
		{
			name:     "single residue",
			codes:    []string{"Gly"},
			expected: 0,
			wantErr:  true,
		},
		{
			name:     "empty",
			codes:    []string{},
			expected: 0,
			wantErr:  true,
		},
		{
			name:     "unknown code",
			codes:    []string{"Gly", "XXX"},
			expected: 0,
			wantErr:  true,
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			got, err := CalculateMolecularWeightFromThreeCode(tt.codes)
			if (err != nil) != tt.wantErr {
				t.Errorf("CalculateMolecularWeightFromThreeCode(%v) error = %v, wantErr %v", tt.codes, err, tt.wantErr)
				return
			}
			if !tt.wantErr {
				if math.Abs(got-tt.expected) > 0.01 {
					t.Errorf("CalculateMolecularWeightFromThreeCode(%v) = %f, want %f", tt.codes, got, tt.expected)
				}
			}
		})
	}
}

func TestCalculateNetCharge(t *testing.T) {
	tests := []struct {
		name     string
		seq      string
		pH       float64
		expected float64
		wantErr  bool
	}{
		{
			name:     "GG at pH 7",
			seq:      "GG",
			pH:       7.0,
			expected: 0.0,
			wantErr:  false,
		},
		{
			name:     "DDD at pH 7 (acidic)",
			seq:      "DDD",
			pH:       7.0,
			expected: -3.0,
			wantErr:  false,
		},
		{
			name:     "KKK at pH 7 (basic)",
			seq:      "KKK",
			pH:       7.0,
			expected: 3.0,
			wantErr:  false,
		},
		{
			name:     "empty",
			seq:      "",
			pH:       7.0,
			expected: 0,
			wantErr:  true,
		},
	}

	for _, tt := range tests {
		t.Run(tt.name, func(t *testing.T) {
			got, err := CalculateNetCharge(tt.seq, tt.pH)
			if (err != nil) != tt.wantErr {
				t.Errorf("CalculateNetCharge(%q, %f) error = %v, wantErr %v", tt.seq, tt.pH, err, tt.wantErr)
				return
			}
			if !tt.wantErr {
				if math.Abs(got-tt.expected) > 0.1 {
					t.Errorf("CalculateNetCharge(%q, %f) = %f, want %f", tt.seq, tt.pH, got, tt.expected)
				}
			}
		})
	}
}

func TestComposition(t *testing.T) {
	comp, err := Composition("GSSSSFSK")
	if err != nil {
		t.Fatalf("Composition() error = %v", err)
	}

	expected := map[string]int{
		"Gly": 1,
		"Ser": 4,
		"Phe": 1,
		"Lys": 1,
	}

	for aa, count := range expected {
		if comp[aa] != count {
			t.Errorf("Composition()[%s] = %d, want %d", aa, comp[aa], count)
		}
	}
}

func TestCompositionError(t *testing.T) {
	_, err := Composition("GXF")
	if err == nil {
		t.Error("Composition() expected error for unknown amino acid, got nil")
	}
}

func BenchmarkCalculateMolecularWeight(b *testing.B) {
	seq := "GSSSSFSKGSSSSFSKGSSSSFSKGSSSSFSK"
	for i := 0; i < b.N; i++ {
		CalculateMolecularWeight(seq)
	}
}
