package ksw

import (
	"github.com/tuneinsight/lattigo/v5/core/rlwe"
	"github.com/tuneinsight/lattigo/v5/ring"
	"github.com/tuneinsight/lattigo/v5/ring/ringqp"
)

type SharedACiphertext struct {
	MetaData *rlwe.MetaData

	ValueA ring.Poly
	ValueB []ring.Poly
}

// [layer]FmtGadgetCiphertext
type FmtGadgetCiphertext struct {
	//Size might be 2
	// [Size][dnum]
	A [][]ringqp.Poly
	// [Size][Size][dnum]
	B [][][]ringqp.Poly
}

type Element[T ring.Poly | ringqp.Poly] struct {
	MetaData *rlwe.MetaData

	ValueA T
	ValueB []T
}
