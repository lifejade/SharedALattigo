package ksw

import (
	"math/bits"

	"github.com/tuneinsight/lattigo/v5/core/rlwe"
	"github.com/tuneinsight/lattigo/v5/he/hefloat"
	"github.com/tuneinsight/lattigo/v5/ring"
	"github.com/tuneinsight/lattigo/v5/ring/ringqp"
	"github.com/tuneinsight/lattigo/v5/utils/sampling"
)

type SharedAKeyGenerator struct {
	Params  hefloat.Parameters
	Maxsize int

	layernum       int
	uniformSampler ringqp.UniformSampler
	xeSampler      ring.Sampler
	ringqp         *ringqp.Ring
}

func NewSharedAKeyGenerator(params hefloat.Parameters, maxSize int) (kgen *SharedAKeyGenerator) {
	if (maxSize-1)&(maxSize) != 0 {
		panic("size must be power of 2")
	}
	kgen = new(SharedAKeyGenerator)
	prng, err := sampling.NewPRNG()
	if err != nil {
		// Sanity check, this error should not happen.
		panic(err)
	}
	kgen.ringqp = params.RingQP()

	kgen.uniformSampler = ringqp.NewUniformSampler(prng, *params.RingQP())
	kgen.xeSampler, _ = ring.NewSampler(prng, params.RingQ(), params.Xe(), false)
	kgen.Maxsize = maxSize
	kgen.Params = params
	kgen.layernum = bits.Len32((uint32(maxSize))) - 1

	return
}

func (kgen *SharedAKeyGenerator) GenSecretKeys() (sks []*rlwe.SecretKey) {

	params := kgen.Params
	ringQP := kgen.ringqp
	sks = make([]*rlwe.SecretKey, kgen.Maxsize)
	for i := range sks {
		sks[i] = rlwe.NewSecretKey(params)
		kgen.xeSampler.AtLevel(params.MaxLevelQ()).Read(sks[i].Value.Q)

		if levelP := sks[i].LevelP(); levelP > -1 {
			ringQP.ExtendBasisSmallNormAndCenter(sks[i].Value.Q, levelP, sks[i].Value.Q, sks[i].Value.P)
		}

		ringQP.NTT(sks[i].Value, sks[i].Value)
		ringQP.MForm(sks[i].Value, sks[i].Value)
	}

	return
}

func (kgen *SharedAKeyGenerator) GenEvaluationKey(params hefloat.Parameters, skInput *rlwe.SecretKey, sksOutput []*rlwe.SecretKey) (res FmtGadgetCiphertext) {
	// layernum := kgen.layernum
	ringQP := kgen.ringqp
	dnum := int((ringQP.LevelQ() + 1 + ringQP.LevelP()) / (ringQP.LevelP() + 1))

	levelQ, levelP := params.MaxLevel(), params.MaxLevelP()

	size := kgen.Maxsize
	fmtswkA := make([][]ringqp.Poly, size)
	for i := range size {
		fmtswkA[i] = make([]ringqp.Poly, dnum)
		for j := range dnum {
			fmtswkA[i][j] = ringQP.NewPoly()
			kgen.uniformSampler.AtLevel(levelQ, levelP).Read(fmtswkA[i][j])
		}
	}
	// column, row, dnum
	fmtswkB := make([][][]ringqp.Poly, size)
	for i := range size {
		fmtswkB[i] = make([][]ringqp.Poly, size)
		for j := range size {
			fmtswkB[i][j] = make([]ringqp.Poly, dnum)
			for u := range dnum {
				fmtswkB[i][j][u] = ringQP.NewPoly()
			}
		}
	}

	//b=a+e
	for i := range size {
		for j := range size {
			for u := range dnum {
				encryptZeroSk(params, kgen.xeSampler, ringQP, sksOutput[i], fmtswkA[j][u], fmtswkB[i][j][u])
			}
		}
	}

	for i := range size {
		AddPolyTimesGadgetVectorToGadgetCiphertext(skInput.Value.Q, fmtswkB[i][i], ringQP)
	}

	res.A = fmtswkA
	res.B = fmtswkB

	// fmt.Println(fmtswkB)

	return res
}

func (kgen *SharedAKeyGenerator) ImprovedGenEvaluationKey(params hefloat.Parameters, skInput *rlwe.SecretKey, sksOutput []*rlwe.SecretKey) (res []FmtGadgetCiphertext) {
	layernum := kgen.layernum
	ringQP := kgen.ringqp
	dnum := int((ringQP.LevelQ() + 1 + ringQP.LevelP()) / (ringQP.LevelP() + 1))

	res = make([]FmtGadgetCiphertext, layernum)
	levelQ, levelP := params.MaxLevel(), params.MaxLevelP()
	for l := range layernum {
		insize := 2
		fmtswkA := make([][]ringqp.Poly, insize)
		for i := range insize {
			fmtswkA[i] = make([]ringqp.Poly, dnum)
			for j := range dnum {
				fmtswkA[i][j] = ringQP.NewPoly()
				kgen.uniformSampler.AtLevel(levelQ, levelP).Read(fmtswkA[i][j])
			}
		}
		// column, row, dnum
		outsize := 2 << l

		fmtswkB := make([][][]ringqp.Poly, outsize)
		for i := range outsize {
			fmtswkB[i] = make([][]ringqp.Poly, insize)
			for j := range insize {
				fmtswkB[i][j] = make([]ringqp.Poly, dnum)
				for u := range dnum {
					fmtswkB[i][j][u] = ringQP.NewPoly()
				}
			}
		}

		//b=a+e
		for i := range outsize {
			for j := range insize {
				for u := range dnum {
					encryptZeroSk(params, kgen.xeSampler, ringQP, sksOutput[i], fmtswkA[j][u], fmtswkB[i][j][u])
				}
			}
		}

		preoutsize := 1 << l
		for i := 0; i < outsize; i++ {
			if l == 0 {
				AddPolyTimesGadgetVectorToGadgetCiphertext(
					skInput.Value.Q,
					fmtswkB[i][i/preoutsize],
					ringQP,
				)
			} else {
				AddPolyTimesGadgetVectorToGadgetCiphertext(
					sksOutput[i%preoutsize].Value.Q,
					fmtswkB[i][i/preoutsize],
					ringQP,
				)
			}
		}

		res[l].A = fmtswkA
		res[l].B = fmtswkB
	}

	// fmt.Println(fmtswkB)

	return res
}

func encryptZeroSk(params hefloat.Parameters, xeSampler ring.Sampler, ringQP *ringqp.Ring, sk *rlwe.SecretKey, a ringqp.Poly, b ringqp.Poly) (err error) {

	levelQ, levelP := params.MaxLevel(), params.MaxLevelP()

	// ct = (e, 0)
	xeSampler.AtLevel(levelQ).Read(b.Q)
	if levelP != -1 {
		ringQP.ExtendBasisSmallNormAndCenter(b.Q, levelP, b.Q, b.P)
	}

	ringQP.NTT(b, b)
	// ct[1] is assumed to be sampled in of the Montgomery domain,
	// thus -as will also be in the Montgomery domain (s is by default), therefore 'e'
	// must be switched to the Montgomery domain.
	ringQP.MForm(b, b)

	// (-a*sk + e, a)
	ringQP.MulCoeffsMontgomeryThenSub(a, sk.Value, b)

	return
}

func AddPolyTimesGadgetVectorToGadgetCiphertext(pt ring.Poly, cts []ringqp.Poly, ringQP *ringqp.Ring) (err error) {

	levelQ := ringQP.LevelQ()
	levelP := ringQP.LevelP()

	ringQ := ringQP.RingQ.AtLevel(levelQ)
	buff := ringQ.NewPoly()

	if levelP != -1 {
		ringQ.MulScalarBigint(pt, ringQP.RingP.AtLevel(levelP).Modulus(), buff) // P * pt
	} else {
		levelP = 0
		buff.CopyLvl(levelQ, pt) // 1 * pt
	}

	BaseRNSDecompositionVectorSize := int((ringQP.LevelQ() + 1 + ringQP.LevelP()) / (ringQP.LevelP() + 1))
	N := ringQ.N()

	var index int

	for i := 0; i < BaseRNSDecompositionVectorSize; i++ {

		// e + (m * P * w^2j) * (q_star * q_tild) mod QP
		//
		// q_prod = prod(q[i*#Pi+j])
		// q_star = Q/qprod
		// q_tild = q_star^-1 mod q_prod
		//
		// Therefore : (pt * P * w^2j) * (q_star * q_tild) = pt*P*w^2j mod q[i*#Pi+j], else 0
		for k := 0; k < levelP+1; k++ {

			index = i*(levelP+1) + k

			// Handle cases where #pj does not divide #qi
			if index >= levelQ+1 {
				break
			}

			qi := ringQ.SubRings[index].Modulus
			p0tmp := buff.Coeffs[index]

			p1tmp := cts[i].Q.Coeffs[index]
			for w := 0; w < N; w++ {
				p1tmp[w] = ring.CRed(p1tmp[w]+p0tmp[w], qi)
			}

		}
	}

	return
}
