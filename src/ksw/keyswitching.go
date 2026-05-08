package ksw

import (
	"math/bits"

	"github.com/tuneinsight/lattigo/v5/core/rlwe"
	"github.com/tuneinsight/lattigo/v5/he/hefloat"
	"github.com/tuneinsight/lattigo/v5/ring"
	"github.com/tuneinsight/lattigo/v5/ring/ringqp"
	"github.com/tuneinsight/lattigo/v5/utils"
)

type SharedASwitcher struct {
	Params  hefloat.Parameters
	Eval    *hefloat.Evaluator
	MaxSize int

	dnum     int
	layernum int

	buffEl  *Element[ringqp.Poly]
	c2QPs   []ringqp.Poly
	cxsNTT  []ring.Poly
	cxsINTT []ring.Poly

	improveBuffValueA []ring.Poly
	improveBuffValueB []ring.Poly
}

func NewSharedASwitcher(params hefloat.Parameters, eval *hefloat.Evaluator, maxSize int) (gsw *SharedASwitcher) {
	gsw = new(SharedASwitcher)
	gsw.Params = params
	gsw.Eval = eval
	gsw.MaxSize = maxSize
	gsw.layernum = bits.Len32(uint32(maxSize)) - 1

	levelQ, levelP := params.MaxLevel(), params.MaxLevelP()
	gsw.dnum = params.BaseRNSDecompositionVectorSize(levelQ, levelP)

	//Todo: this is a temporary solution, we should use a pool instead of a fixed size buffer
	gsw.c2QPs = make([]ringqp.Poly, maxSize)
	for i := range gsw.c2QPs {
		gsw.c2QPs[i] = params.RingQP().NewPoly()
	}

	gsw.cxsNTT = make([]ring.Poly, maxSize)
	for i := range gsw.cxsNTT {
		gsw.cxsNTT[i] = params.RingQ().NewPoly()
	}
	gsw.cxsINTT = make([]ring.Poly, maxSize)
	for i := range gsw.cxsINTT {
		gsw.cxsINTT[i] = params.RingQ().NewPoly()
	}

	buffEl := new(Element[ringqp.Poly])
	buffEl.ValueA = params.RingQP().NewPoly()
	buffEl.ValueB = make([]ringqp.Poly, maxSize)
	for i := range buffEl.ValueB {
		buffEl.ValueB[i] = params.RingQP().NewPoly()
	}
	gsw.buffEl = buffEl

	gsw.improveBuffValueA = make([]ring.Poly, maxSize)
	for i := range gsw.improveBuffValueA {
		gsw.improveBuffValueA[i] = params.RingQ().NewPoly()
	}
	gsw.improveBuffValueB = make([]ring.Poly, maxSize)
	for i := range gsw.improveBuffValueB {
		gsw.improveBuffValueB[i] = params.RingQ().NewPoly()
	}

	return gsw
}

func (gsw *SharedASwitcher) MakeCiphertext() (ct *SharedACiphertext) {
	ringQ := gsw.Eval.GetParameters().RingQ()
	maxsize := gsw.MaxSize

	ct = new(SharedACiphertext)
	ct.ValueA = ringQ.NewPoly()
	ct.ValueB = make([]ring.Poly, maxsize)
	for i := range ct.ValueB {
		ct.ValueB[i] = ringQ.NewPoly()
	}

	return ct
}
func (gsw *SharedASwitcher) FmtSwitchNew(fmtkey FmtGadgetCiphertext, cts []*rlwe.Ciphertext) (ct *SharedACiphertext) {
	N := len(cts)
	ringQ := gsw.Eval.GetParameters().RingQ()

	ct = gsw.MakeCiphertext()

	cxs := gsw.cxsNTT
	for i := range cts {
		cxs[i] = cts[i].Value[1]
	}

	gsw.GadgetProduct(cts[0].Level(), cxs, fmtkey, &Element[ring.Poly]{ValueA: ct.ValueA, ValueB: ct.ValueB})

	for i := range N {
		ringQ.Add(cts[i].Value[0], ct.ValueB[i], ct.ValueB[i])
		ringQ.Reduce(ct.ValueB[i], ct.ValueB[i])
	}

	return ct
}

func (gsw *SharedASwitcher) GadgetProduct(levelQ int, cx []ring.Poly, gadgetCt FmtGadgetCiphertext, ct *Element[ring.Poly]) {
	params := gsw.Params
	levelQ = utils.Min(levelQ, params.MaxLevel())
	levelP := params.MaxLevelP()

	ctTmp := gsw.buffEl
	ctTmp.ValueA.Q.Zero()
	ctTmp.ValueA.P.Zero()
	for i := range ctTmp.ValueB {
		ctTmp.ValueB[i].Q.Zero()
		ctTmp.ValueB[i].P.Zero()
	}

	gsw.GadgetProductMultiplePLazy(levelQ, cx, gadgetCt, ctTmp)

	gsw.Eval.BasisExtender.ModDownQPtoQNTT(levelQ, levelP, ctTmp.ValueA.Q, ctTmp.ValueA.P, ct.ValueA)
	for i := range len(cx) {
		gsw.Eval.BasisExtender.ModDownQPtoQNTT(levelQ, levelP, ctTmp.ValueB[i].Q, ctTmp.ValueB[i].P, ct.ValueB[i])
	}
}

// input must be ntt form
func (gsw *SharedASwitcher) GadgetProductMultiplePLazy(levelQ int, cxs []ring.Poly, gadgetCt FmtGadgetCiphertext, res *Element[ringqp.Poly]) {
	levelP := gsw.Params.MaxLevelP()
	ringQP := gsw.Params.RingQP().AtLevel(levelQ, levelP)
	ringQ := ringQP.RingQ
	ringP := ringQP.RingP
	eval := gsw.Eval

	BaseRNSDecompositionVectorSize := gsw.dnum

	N := len(cxs)

	c2QPs := gsw.c2QPs
	for i := range c2QPs {
		c2QPs[i].Q.Zero()
		c2QPs[i].P.Zero()
	}
	cxsNTT := cxs
	cxsINTT := gsw.cxsINTT
	for i := range N {
		ringQ.INTT(cxsNTT[i], cxsINTT[i])
	}

	// var reduce int
	for i := 0; i < BaseRNSDecompositionVectorSize; i++ {

		for j := range N {
			eval.DecomposeSingleNTT(levelQ, levelP, levelP+1, i, cxsNTT[j], cxsINTT[j], c2QPs[j].Q, c2QPs[j].P)
		}

		for j := range N {
			ringQP.MulCoeffsMontgomeryLazyThenAddLazy(gadgetCt.A[j][i], c2QPs[j], res.ValueA)
			ringQ.Reduce(res.ValueA.Q, res.ValueA.Q)
			ringP.Reduce(res.ValueA.P, res.ValueA.P)
		}

		for j := range N {
			for k := range N {
				ringQP.MulCoeffsMontgomeryLazyThenAddLazy(gadgetCt.B[j][k][i], c2QPs[k], res.ValueB[j])
				ringQ.Reduce(res.ValueB[j].Q, res.ValueB[j].Q)
				ringP.Reduce(res.ValueB[j].P, res.ValueB[j].P)
			}
		}

	}

	return
}

func (gsw *SharedASwitcher) ImproveFmtSwitchNew(fmtkey []FmtGadgetCiphertext, cts []*rlwe.Ciphertext) (ct *SharedACiphertext) {
	maxSize := len(cts)
	if maxSize != gsw.MaxSize {
		panic("maxsize must be same with params")
	}

	ringQ := gsw.Eval.GetParameters().RingQ()
	layernum := gsw.layernum

	ct = gsw.MakeCiphertext()

	valueAs := gsw.improveBuffValueA
	valueBs := gsw.improveBuffValueB
	for i := range cts {
		valueAs[i].Copy(cts[i].Value[1])
	}
	for i := range valueBs {
		valueBs[i].Zero()
	}

	level := cts[0].Level()
	// l is 0
	bundle := gsw.MaxSize / 2
	for b := range bundle {
		gsw.ImproveGadgetProduct(level, valueAs[2*b:2*b+2], fmtkey[0], &Element[ring.Poly]{ValueA: valueAs[b], ValueB: valueBs[2*b : 2*b+2]}, 2, 2)
	}
	for i := range maxSize {
		ringQ.Add(cts[i].Value[0], valueBs[i], ct.ValueB[i])
		ringQ.Reduce(ct.ValueB[i], ct.ValueB[i])
	}

	// l is bigger than 1
	for l := range layernum {
		if l == 0 {
			continue
		}
		for i := range valueBs {
			valueBs[i].Zero()
		}

		size := 2 << l
		bundle := gsw.MaxSize / size

		for b := range bundle {
			gsw.ImproveGadgetProduct(level, valueAs[2*b:2*b+2], fmtkey[l], &Element[ring.Poly]{ValueA: valueAs[b], ValueB: valueBs[size*b : size*b+size]}, 2, size)
		}
		for i := range maxSize {
			ringQ.Add(ct.ValueB[i], valueBs[i], ct.ValueB[i])
			ringQ.Reduce(ct.ValueB[i], ct.ValueB[i])
		}
	}

	ct.ValueA.Copy(valueAs[0])
	return ct
}

func (gsw *SharedASwitcher) ImproveGadgetProduct(levelQ int, cx []ring.Poly, gadgetCt FmtGadgetCiphertext, ct *Element[ring.Poly], insize, outsize int) {
	params := gsw.Params
	levelQ = utils.Min(levelQ, params.MaxLevel())
	levelP := params.MaxLevelP()

	ctTmp := gsw.buffEl
	ctTmp.ValueA.Q.Zero()
	ctTmp.ValueA.P.Zero()
	for i := range outsize {
		ctTmp.ValueB[i].Q.Zero()
		ctTmp.ValueB[i].P.Zero()
	}
	gsw.ImproveGadgetProductMultiplePLazy(levelQ, cx, gadgetCt, ctTmp, insize, outsize)

	gsw.Eval.BasisExtender.ModDownQPtoQNTT(levelQ, levelP, ctTmp.ValueA.Q, ctTmp.ValueA.P, ct.ValueA)
	for i := range outsize {
		gsw.Eval.BasisExtender.ModDownQPtoQNTT(levelQ, levelP, ctTmp.ValueB[i].Q, ctTmp.ValueB[i].P, ct.ValueB[i])
	}
}

// input must be ntt form
func (gsw *SharedASwitcher) ImproveGadgetProductMultiplePLazy(levelQ int, cxs []ring.Poly, gadgetCt FmtGadgetCiphertext, res *Element[ringqp.Poly], insize, outsize int) {
	levelP := gsw.Params.MaxLevelP()
	ringQP := gsw.Params.RingQP().AtLevel(levelQ, levelP)
	ringQ := ringQP.RingQ
	ringP := ringQP.RingP
	eval := gsw.Eval

	BaseRNSDecompositionVectorSize := gsw.dnum
	if insize != len(cxs) {
		panic("insize must be same with cxs")
	}
	if outsize != len(gadgetCt.B) {
		panic("outsize must be same with gadgetCt.B")
	}

	c2QPs := gsw.c2QPs
	for i := range c2QPs {
		c2QPs[i].Q.Zero()
		c2QPs[i].P.Zero()
	}
	cxsNTT := cxs
	cxsINTT := gsw.cxsINTT
	for i := range insize {
		ringQ.INTT(cxsNTT[i], cxsINTT[i])
	}

	// var reduce int
	for i := 0; i < BaseRNSDecompositionVectorSize; i++ {

		for j := range insize {
			eval.DecomposeSingleNTT(levelQ, levelP, levelP+1, i, cxsNTT[j], cxsINTT[j], c2QPs[j].Q, c2QPs[j].P)
		}

		for j := range insize {
			ringQP.MulCoeffsMontgomeryLazyThenAddLazy(gadgetCt.A[j][i], c2QPs[j], res.ValueA)
			ringQ.Reduce(res.ValueA.Q, res.ValueA.Q)
			ringP.Reduce(res.ValueA.P, res.ValueA.P)
		}

		for j := range outsize {
			for k := range insize {
				ringQP.MulCoeffsMontgomeryLazyThenAddLazy(gadgetCt.B[j][k][i], c2QPs[k], res.ValueB[j])
				ringQ.Reduce(res.ValueB[j].Q, res.ValueB[j].Q)
				ringP.Reduce(res.ValueB[j].P, res.ValueB[j].P)
			}
		}

	}
	return
}
