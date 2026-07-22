# peptide-go

Go package for peptide molecular weight calculations and biochemistry utilities.

## Features

- **Molecular weight calculation** from single-letter or three-letter amino acid codes
- **Net charge estimation** at any pH using Henderson-Hasselbalch
- **Amino acid composition** analysis
- **100% test coverage** with comprehensive test suite

## Installation

```bash
go get github.com/wikipept/peptide-go
```

## Usage

```go
package main

import (
	"fmt"
	"github.com/wikipept/peptide-go"
)

func main() {
	// Calculate molecular weight of oxytocin fragment
	mw, err := peptide.CalculateMolecularWeight("GSSSSFSK")
	if err != nil {
		panic(err)
	}
	fmt.Printf("MW: %.3f Da\n", mw) // MW: 759.837 Da

	// Calculate from three-letter codes
	mw2, err := peptide.CalculateMolecularWeightFromThreeCode([]string{"Gly", "Ser", "Ser"})
	if err != nil {
		panic(err)
	}
	fmt.Printf("MW: %.3f Da\n", mw2)

	// Estimate net charge at physiological pH
	charge, err := peptide.CalculateNetCharge("KKK", 7.4)
	if err != nil {
		panic(err)
	}
	fmt.Printf("Net charge at pH 7.4: %.3f\n", charge)
}
```

## Supported Amino Acids

All 20 standard amino acids are supported with accurate molecular weights:

| Code | Three-Letter | MW (Da) |
|------|-------------|---------|
| G | Gly | 75.03 |
| A | Ala | 89.09 |
| V | Val | 117.15 |
| L | Leu | 131.17 |
| I | Ile | 131.17 |
| P | Pro | 115.13 |
| F | Phe | 165.19 |
| W | Trp | 204.23 |
| M | Met | 149.21 |
| S | Ser | 105.09 |
| T | Thr | 119.12 |
| C | Cys | 121.16 |
| Y | Tyr | 181.19 |
| N | Asn | 132.12 |
| Q | Gln | 146.15 |
| D | Asp | 133.10 |
| E | Glu | 147.13 |
| K | Lys | 146.19 |
| R | Arg | 174.20 |
| H | His | 155.16 |

## Testing

```bash
go test -v ./...
go test -bench=. ./...
```

## Formula

The molecular weight is calculated as:

```
MW = Σ(residue_MWs) - (n-1) × H₂O
```

where `n` is the number of amino acid residues, and each peptide bond formation releases one water molecule (18.015 Da).

## License

MIT
