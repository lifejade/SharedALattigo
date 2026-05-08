package main

import (
	"fmt"
	"math/cmplx"
	"runtime"
	"sharedA/src/ksw"
	"sync"
	"time"

	"github.com/tuneinsight/lattigo/v5/core/rlwe"
	"github.com/tuneinsight/lattigo/v5/he/hefloat"
	"github.com/tuneinsight/lattigo/v5/utils/sampling"
)

func main() {
	trynum := 10
	MaxSize := 64

	//CPU full power
	runtime.GOMAXPROCS(runtime.NumCPU())

	//ckks parameter init
	SchemeParams := hefloat.ParametersLiteral{
		LogN:            16,
		LogQ:            []int{48, 40, 40, 40, 40, 40, 40, 40, 40, 40},
		LogP:            []int{52, 52, 52},
		LogDefaultScale: 40,
	}
	params, err := hefloat.NewParametersFromLiteral(SchemeParams)
	if err != nil {
		panic(err)
	}
	kgen := rlwe.NewKeyGenerator(params)
	sk := kgen.GenSecretKeyNew()
	pk := kgen.GenPublicKeyNew(sk)
	rlk := kgen.GenRelinearizationKeyNew(sk)

	// generate keys - Rotating key
	rotidx := []int{0, 1, 2}
	galEls := make([]uint64, len(rotidx))
	for i, x := range rotidx {
		galEls[i] = params.GaloisElement(x)
	}
	rtk := make([]*rlwe.GaloisKey, len(galEls))
	var wg sync.WaitGroup
	wg.Add(len(galEls))
	for i := range galEls {
		i := i

		go func() {
			defer wg.Done()
			kgen_ := rlwe.NewKeyGenerator(params)
			rtk[i] = kgen_.GenGaloisKeyNew(galEls[i], sk)
		}()
	}
	wg.Wait()

	//generate -er
	encryptor := rlwe.NewEncryptor(params, pk)
	decryptor := rlwe.NewDecryptor(params, sk)
	encoder := hefloat.NewEncoder(params)
	evk := rlwe.NewMemEvaluationKeySet(rlk, rtk...)
	evaluator := hefloat.NewEvaluator(params, evk)

	_, _, _, _ = encoder, encryptor, evaluator, decryptor

	SharedAkgen := ksw.NewSharedAKeyGenerator(params, MaxSize)
	sks := SharedAkgen.GenSecretKeys()
	gsw := ksw.NewSharedASwitcher(params, evaluator, MaxSize)

	for i := range trynum {
		fmt.Println("try number : ", i)
		checkFMTSwitching(params, encoder, encryptor, decryptor, sk, sks, SharedAkgen, gsw, MaxSize)
		checkImprovedFMTSwitching(params, encoder, encryptor, decryptor, sk, sks, SharedAkgen, gsw, MaxSize)
		fmt.Println("//////////////////////////////////////")
		fmt.Println()
	}
}

func checkFMTSwitching(params hefloat.Parameters, encoder *hefloat.Encoder, encryptor *rlwe.Encryptor, decryptor *rlwe.Decryptor, sk *rlwe.SecretKey, sks []*rlwe.SecretKey,
	SharedAkgen *ksw.SharedAKeyGenerator, gsw *ksw.SharedASwitcher, MaxSize int) {

	slotN := params.MaxSlots()

	cts := make([]*rlwe.Ciphertext, MaxSize)
	values := make([][]complex128, MaxSize)
	{
		for j := range cts {
			values[j] = make([]complex128, slotN)
			for i := range values[j] {
				values[j][i] = sampling.RandComplex128(-1, 1)
			}
			pt := hefloat.NewPlaintext(params, params.MaxLevel())
			encoder.Encode(values[j], pt)
			cts[j], _ = encryptor.EncryptNew(pt)
		}
	}
	starttime := time.Now()
	fmtkey := SharedAkgen.GenEvaluationKey(params, sk, sks)
	elapse := time.Since(starttime)
	fmt.Println("FMT evaluation key generation time:", elapse)

	//fmt-swk gen end
	starttime = time.Now()
	SharedARes := gsw.FmtSwitchNew(fmtkey, cts)
	elapse = time.Since(starttime)
	fmt.Println("FMT switching time:", elapse)

	maxerr := 0.0
	{
		ptvalues := make([]complex128, slotN)

		for j := range cts {
			ptres := decryptor.DecryptNew(cts[j])
			if err := encoder.Decode(ptres, ptvalues); err != nil {
				panic(err)
			}

			for i := range ptvalues {
				err := cmplx.Abs(ptvalues[i] - values[j][i])
				if err > maxerr {
					maxerr = err
				}
			}
		}

	}
	fmt.Println("plain err : ", maxerr)

	maxerr = 0.0
	{
		ctres := cts[0].CopyNew()
		for j := range MaxSize {
			ctres.Value[0] = SharedARes.ValueB[j]
			ctres.Value[1] = SharedARes.ValueA

			decryptor2 := rlwe.NewDecryptor(params, sks[j])
			ptvalues := make([]complex128, slotN)

			ptres := decryptor2.DecryptNew(ctres)
			if err := encoder.Decode(ptres, ptvalues); err != nil {
				panic(err)
			}
			for i := range ptvalues {
				err := cmplx.Abs(ptvalues[i] - values[j][i])
				if err > maxerr {
					maxerr = err
				}
			}

		}
		fmt.Println("sharedA err : ", maxerr)
	}
	fmt.Println()
}

func checkImprovedFMTSwitching(params hefloat.Parameters, encoder *hefloat.Encoder, encryptor *rlwe.Encryptor, decryptor *rlwe.Decryptor, sk *rlwe.SecretKey, sks []*rlwe.SecretKey,
	SharedAkgen *ksw.SharedAKeyGenerator, gsw *ksw.SharedASwitcher, MaxSize int) {

	slotN := params.MaxSlots()

	cts := make([]*rlwe.Ciphertext, MaxSize)
	values := make([][]complex128, MaxSize)
	{
		for j := range cts {
			values[j] = make([]complex128, slotN)
			for i := range values[j] {
				values[j][i] = sampling.RandComplex128(-1, 1)
			}
			pt := hefloat.NewPlaintext(params, params.MaxLevel())
			encoder.Encode(values[j], pt)
			cts[j], _ = encryptor.EncryptNew(pt)
		}
	}

	starttime := time.Now()
	fmtkey := SharedAkgen.ImprovedGenEvaluationKey(params, sk, sks)
	elapse := time.Since(starttime)
	fmt.Println("Improved FMT evaluation key generation time:", elapse)

	//fmt-swk gen end
	starttime = time.Now()
	SharedARes := gsw.ImproveFmtSwitchNew(fmtkey, cts)
	elapse = time.Since(starttime)
	fmt.Println("Improved FMT switching time:", elapse)

	maxerr := 0.0
	{
		ptvalues := make([]complex128, slotN)

		for j := range cts {
			ptres := decryptor.DecryptNew(cts[j])
			if err := encoder.Decode(ptres, ptvalues); err != nil {
				panic(err)
			}

			for i := range ptvalues {
				err := cmplx.Abs(ptvalues[i] - values[j][i])
				if err > maxerr {
					maxerr = err
				}
			}
		}

	}
	fmt.Println("plain err : ", maxerr)

	maxerr = 0.0
	{
		ctres := cts[0].CopyNew()
		for j := range MaxSize {
			ctres.Value[0] = SharedARes.ValueB[j]
			ctres.Value[1] = SharedARes.ValueA

			decryptor2 := rlwe.NewDecryptor(params, sks[j])
			ptvalues := make([]complex128, slotN)

			ptres := decryptor2.DecryptNew(ctres)
			if err := encoder.Decode(ptres, ptvalues); err != nil {
				panic(err)
			}
			for i := range ptvalues {
				err := cmplx.Abs(ptvalues[i] - values[j][i])
				if err > maxerr {
					maxerr = err
				}
			}

		}
		fmt.Println("sharedA err : ", maxerr)
	}

	fmt.Println()
}
