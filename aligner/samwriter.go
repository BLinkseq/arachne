package aligner

import (
	"bytes"
	"fmt"
	"strconv"

	sam "github.com/biogo/hts/sam"
)

func fixCigar(in []uint32) []uint32 {
	var out = make([]uint32, len(in))
	for i := range len(in) / 2 {
		idx := i * 2
		if int(in[idx]) >= len(cigartable) {
			panic(fmt.Sprintf("invalid BAM CIGAR operation code %d", in[idx]))
		}
		out[idx] = cigartable[int(in[idx])]
		out[idx+1] = in[idx+1]
	}
	return out
}

func buildRecord(aln, primary *Alignment, debugTags *bool, contigs map[string]*sam.Reference) *sam.Record {
	rec := &sam.Record{}
	// replace b.Contigs[...] with contigs[...]

	ref := contigs[aln.contig]
	var flags int32

	if aln.IsUnmapped() {
		aln.pos = -1
		aln.mapq = 0
	}
	// a single-end (long) read is written as an unpaired record
	if aln.mate_id >= 0 && !aln.single_end {
		flags |= 1
		if aln.is_proper {
			if aln == primary {
				flags |= 0x2
			} else {
				if isPair(aln, primary.mate_alignment) {
					flags |= 0x2
				}
			}
		}

		if primary.mate_alignment.pos == -1 || (!primary.is_proper && primary.mate_alignment.score-17 < 19) {
			// Mate is unmapped
			flags |= 0x8
			rec.MatePos = -1
			rec.MateRef = nil
		} else {
			// Mate mapped
			if primary.mate_alignment.reversed {
				flags |= 0x20
			}
			rec.MateRef = contigs[primary.mate_alignment.contig]
			rec.MatePos = int(primary.mate_alignment.pos)
		}

		if aln.read1 {
			flags |= 0x40
		} else {
			flags |= 0x80
		}

		if primary.mate_alignment.pos == -1 {
			rec.MateRef = nil
			rec.TempLen = 0
		} else if aln == primary && aln.pos != -1 {
			// aln.pos == -1 (unmapped, possibly just demoted above) would make
			// mate.aend - aln.pos equal the mate's coordinate on the contig.
			if aln.contig == aln.mate_alignment.contig && (primary.is_proper || primary.mate_alignment.score-17 >= 19) {
				if aln.reversed {
					rec.TempLen = -int(aln.aend - aln.mate_alignment.pos)
				} else {
					rec.TempLen = int(aln.mate_alignment.aend - aln.pos)
				}
			} else {
				rec.TempLen = 0
			}
		} else {
			rec.TempLen = 0
		}
	} else {
		rec.MatePos = -1
		rec.MateRef = nil
	}

	// a split (supplementary) record shares the duplicate status of its primary
	if primary.duplicate {
		flags |= 0x400
	}

	if aln != primary {
		// Only a split piece is ever written next to its primary. It is a
		// chimeric part of the read, so SAM calls it supplementary (0x800), not
		// secondary (0x100, an alternative placement of the same segment).
		flags |= 2048
	}

	rec.Ref = ref

	rec.MapQ = byte(aln.mapq)
	if aln.pos == -1 {
		flags |= 0x4
		rec.MapQ = byte(0)
		rec.Ref = nil
	}
	if aln.reversed {
		flags |= 0x10
	}
	rec.Name = string(*aln.read_name)
	rec.Flags = sam.Flags(flags)

	seq := *aln.read_seq
	pos := int(aln.pos)
	cigar := fixCigar(aln.cigar)
	qual := *aln.read_qual

	if aln.reversed {
		seq = ReverseComp(seq)
		qual = ReverseQual(qual)
	}

	if primary != aln {
		//var deltapos int // NOTE: never assigned — this block is currently a no-op; check HardClip's contract
		seq, qual, cigar = HardClip(seq, qual, cigar, aln.reversed)
		//if pos > 0 {
		//	pos += deltapos
		//}
	}

	rec.Pos = pos
	rec.Cigar = FixCigar(cigar)
	rec.Seq = sam.NewSeq(seq)
	rec.Qual = FixQual(qual)

	aux := []sam.Aux{}
	as := AuxifyInt(auxAS, aln.score)
	if len(*aln.read_group) > 0 {
		rg := AuxifyString(auxRG, []byte(*aln.read_group))
		aux = append(aux, sam.Aux(rg))
	}
	if aln.mapq_data != nil {
		xs := AuxifyInt(auxXS, int(aln.mapq_data.second_best_score))
		aux = append(aux, sam.Aux(xs))
		as = AuxifyInt(auxAS, int(aln.mapq_data.score))

		var xcBuf []byte
		if aln.mapq_data.second_best != nil {
			mismatchReadLocs := aln.mapq_data.second_best.mismatchReadLocs
			mismatchLocs := aln.mapq_data.second_best.mismatchLocs
			xcBuf = make([]byte, 0, len(mismatchReadLocs)*8)
			for i := range mismatchReadLocs {
				xcBuf = strconv.AppendInt(xcBuf, int64(mismatchLocs[i]), 10)
				xcBuf = append(xcBuf, ',')
				xcBuf = strconv.AppendInt(xcBuf, int64(mismatchReadLocs[i]), 10)
				xcBuf = append(xcBuf, ',', '1', ';')
			}
		}
		xc := AuxifyString(auxXC, xcBuf)
		if len(xcBuf) > 0 {
			aux = append(aux, sam.Aux(xc))
		}

		mismatchReadLocs := aln.mismatchReadLocs
		mismatchLocs := aln.mismatchLocs
		acBuf := make([]byte, 0, len(mismatchReadLocs)*8)
		for i := range mismatchReadLocs {
			acBuf = strconv.AppendInt(acBuf, int64(mismatchLocs[i]), 10)
			acBuf = append(acBuf, ',')
			acBuf = strconv.AppendInt(acBuf, int64(mismatchReadLocs[i]), 10)
			acBuf = append(acBuf, ',', '1', ';')
		}
		ac := AuxifyString(auxAC, acBuf)
		if len(acBuf) > 0 {
			aux = append(aux, sam.Aux(ac))
		}
	}
	aux = append(aux, sam.Aux(as))

	second_best_active_molecule := 0
	if aln.mapq_data != nil && aln.mapq_data.second_best != nil && aln.mapq_data.second_best.active_molecule {
		second_best_active_molecule = 1
	}
	xm := AuxifyString(auxXM, []byte(strconv.FormatInt(int64(second_best_active_molecule), 10)))
	aux = append(aux, sam.Aux(xm))

	active_molecule := "0"
	if aln.active_molecule {
		active_molecule = "1"
	}
	am := AuxifyString(auxAM, []byte(active_molecule))
	aux = append(aux, sam.Aux(am))

	tandem := 0
	if aln.mapq_data != nil && aln.mapq_data.second_best != nil && aln.molecule_id == aln.mapq_data.second_best.molecule_id {
		tandem = 1
	}
	xt := AuxifyInt(auxXT, tandem)
	aux = append(aux, sam.Aux(xt))

	var secondaryAlignment *Alignment
	if aln.secondary != nil {
		secondaryAlignment = aln.secondary
	} else if aln.primary != nil {
		secondaryAlignment = aln.primary
	}
	if secondaryAlignment != nil && secondaryAlignment.pos > -1 {
		cigarBytes := secondaryAlignment.cigar
		strandByte := byte('+')
		if secondaryAlignment.reversed {
			strandByte = '-'
			cigarBytes = reverseCigar(cigarBytes)
		}

		cigarBuf := make([]byte, 0, len(cigarBytes)*3)
		indelLength := 0
		for cig := 0; cig < len(cigarBytes); cig += 2 {
			var cigChar byte
			if cigarBytes[cig] == 3 && aln.secondary != nil {
				cigChar = 'H'
			} else {
				cigChar = cigarCharacter[cigarBytes[cig]][0]
			}
			if cigarBytes[cig] == 1 || cigarBytes[cig] == 2 {
				indelLength += int(cigarBytes[cig+1])
			}
			cigarBuf = strconv.AppendInt(cigarBuf, int64(cigarBytes[cig+1]), 10)
			cigarBuf = append(cigarBuf, cigChar)
		}

		sndBuf := make([]byte, 0, len(secondaryAlignment.contig)+len(cigarBuf)+24)
		sndBuf = append(sndBuf, secondaryAlignment.contig...)
		sndBuf = append(sndBuf, ',')
		sndBuf = strconv.AppendInt(sndBuf, int64(secondaryAlignment.pos)+1, 10) // SA POS is 1-based
		sndBuf = append(sndBuf, ',', strandByte, ',')
		sndBuf = append(sndBuf, cigarBuf...)
		sndBuf = append(sndBuf, ',')
		sndBuf = strconv.AppendInt(sndBuf, int64(secondaryAlignment.mapq), 10)
		sndBuf = append(sndBuf, ',')
		sndBuf = strconv.AppendInt(sndBuf, int64(len(secondaryAlignment.mismatchLocs)+indelLength), 10)
		sndBuf = append(sndBuf, ';')

		sa := AuxifyString(auxSA, sndBuf)
		aux = append(aux, sam.Aux(sa))
	}

	if *debugTags && aln.mapq_data != nil {
		addAuxDebug(aln, primary, aux)
	}

	bx := AuxifyString(auxBX, *aln.barcode)
	aux = append(aux, sam.Aux(bx))
	vx := AuxifyInt(auxVX, 0)
	if aln.valid_barcode {
		vx = AuxifyInt(auxVX, 1)
	}
	aux = append(aux, sam.Aux(vx))

	if aln.active_molecule {
		md := AuxifyString(auxDM, []byte(strconv.FormatFloat(aln.molecule_difference, 'f', 6, 64)))
		aux = append(aux, sam.Aux(md))
	}

	if *AddComments && len(*aln.comments) > 0 {
		for field := range bytes.SplitSeq(*aln.comments, _TAB) {
			a, err := sam.ParseAux(field)
			if err != nil {
				// ignore malformed field
				continue
			}
			aux = append(aux, sam.Aux(a))
		}
	}
	rec.AuxFields = aux
	return rec
}

func flushToChannel(alignments [][]*Alignment, out chan *sam.Record, contigs map[string]*sam.Reference, debugTags *bool) {
	for _, alignmentArray := range alignments {
		if len(alignmentArray) == 0 {
			panic("read has no alignments")
		}
		read_output := false
		for _, alignment := range alignmentArray {
			if alignment.active {
				// a single-end read has no mate: its empty second slot is bookkeeping only
				if alignment.single_end && !alignment.read1 {
					read_output = true
					continue
				}
				// read_output tracks that this read_id's active alignment
				// was found (the invariant below), independent of whether
				// the record actually gets sent to the output channel.
				read_output = true
				rec := buildRecord(alignment, alignment, debugTags, contigs)
				if !*noUnmapped || rec.Flags&sam.Unmapped == 0 {
					out <- rec
					if alignment.secondary != nil {
						out <- buildRecord(alignment.secondary, alignment, debugTags, contigs)
					}
				}
			}
		}
		if !read_output {
			panic("read has alignments but none is active")
		}
	}
}

// Add auxilary tags with debug information. Modifies aux in-place
func addAuxDebug(aln, primary *Alignment, aux []sam.Aux) {
	// NOTE: these statistics generally refer to the configuration of the active molecules after the
	// Arachne optimization process has finished.

	// Total number of alignments returned by BWA
	cp := AuxifyString(auxCP, []byte(strconv.FormatInt(int64(aln.mapq_data.copies), 10)))
	aux = append(aux, sam.Aux(cp))

	// number of alignments in active molecules
	cm := AuxifyString(auxCM, []byte(strconv.FormatInt(int64(aln.mapq_data.copies_in_active_molecules), 10)))
	aux = append(aux, sam.Aux(cm))

	// number of unique active molecules
	cu := AuxifyString(auxCU, []byte(strconv.FormatInt(int64(aln.mapq_data.unique_molecules_active), 10)))
	aux = append(aux, sam.Aux(cu))

	// Alignments outside active molecules
	cs := AuxifyString(auxCS, []byte(strconv.FormatInt(int64(aln.mapq_data.copies_outside_active_molecules), 10)))
	aux = append(aux, sam.Aux(cs))

	// Total number of active alignments in the molecule containing the alignment
	rd := AuxifyString(auxRD, []byte(strconv.FormatInt(int64(aln.mapq_data.reads_in_molecule), 10)))
	aux = append(aux, sam.Aux(rd))

	// Alignment of the read-pair forms a 'proper' read-pair: reads have the correct relative orientation & distance.
	pp := AuxifyString(auxPP, []byte(strconv.FormatBool(aln.is_proper)))
	aux = append(aux, sam.Aux(pp))

	// A string representation of the alignments for this read that fall in active molecules.
	aa := AuxifyString(auxAA, []byte(aln.mapq_data.active_alignments_in_molecules))
	aux = append(aux, sam.Aux(aa))

	// Confidence score for the existence of the molecule containing this alignment
	mc := AuxifyString(auxMC, []byte(strconv.FormatFloat(float64(aln.molecule_confidence), 'f', 6, 64)))
	aux = append(aux, sam.Aux(mc))

	ms := AuxifyString(auxMS, []byte(strconv.FormatFloat(float64(aln.sum_move_probability_change), 'f', 6, 64)))
	aux = append(aux, sam.Aux(ms))

	// Mate alignment score
	ps := AuxifyString(auxPS, []byte(strconv.FormatInt(int64(primary.mate_alignment.score), 10)))
	aux = append(aux, sam.Aux(ps))

	pl := AuxifyString(auxPL, []byte(strconv.FormatFloat(float64(primary.mate_alignment.log_alignment_probability), 'f', 6, 64)))
	aux = append(aux, sam.Aux(pl))

	// Count of alignment operations in this alignment
	ac := AuxifyString(auxAC, []byte("Match:"+strconv.FormatInt(int64(aln.matches), 10)+":Mismatches:"+strconv.FormatInt(int64(aln.mismatches), 10)+":Indels:"+strconv.FormatInt(int64(aln.indels), 10)+":soft_clipped:"+strconv.FormatInt(int64(aln.soft_clipped), 10)))
	aux = append(aux, sam.Aux(ac))

	// Count of alignment operations in the mate of this alignment
	pc := AuxifyString(auxPC, []byte("Match:"+strconv.FormatInt(int64(primary.mate_alignment.matches), 10)+":Mismatches:"+strconv.FormatInt(int64(primary.mate_alignment.mismatches), 10)+":Indels:"+strconv.FormatInt(int64(primary.mate_alignment.indels), 10)+":soft_clipped:"+strconv.FormatInt(int64(primary.mate_alignment.soft_clipped), 10)))
	aux = append(aux, sam.Aux(pc))
	if aln.mapq_data.second_best != nil {
		second_best_log_probability := AuxifyString(auxXL, []byte(strconv.FormatFloat(aln.mapq_data.second_best.log_alignment_probability, 'f', 6, 64)))
		aux = append(aux, sam.Aux(second_best_log_probability))

		second_best_proper_pair := AuxifyString(auxXP, []byte(strconv.FormatBool(aln.mapq_data.second_best_proper_pair)))
		aux = append(aux, sam.Aux(second_best_proper_pair))

		second_best_molecule_reads := AuxifyString(auxXR, []byte(strconv.FormatInt(int64(aln.mapq_data.second_best_molecule_reads), 10)))
		aux = append(aux, sam.Aux(second_best_molecule_reads))

		second_best_molecule_confidence := AuxifyString(auxXC, []byte(strconv.FormatFloat(aln.mapq_data.second_best_molecule_confidence, 'f', 6, 64)))
		aux = append(aux, sam.Aux(second_best_molecule_confidence))

		if aln.mapq_data.second_best.mate_alignment != nil {
			xm := AuxifyString(auxXM, []byte(strconv.FormatFloat(float64(aln.mapq_data.second_best.mate_alignment.log_alignment_probability), 'f', 6, 64)))
			aux = append(aux, sam.Aux(xm))

			xz := AuxifyString(auxXZ, []byte("Match:"+strconv.FormatInt(int64(aln.mapq_data.second_best.mate_alignment.matches), 10)+":Mismatches:"+strconv.FormatInt(int64(aln.mapq_data.second_best.mate_alignment.mismatches), 10)+":Indels:"+strconv.FormatInt(int64(aln.mapq_data.second_best.mate_alignment.indels), 10)+":soft_clipped:"+strconv.FormatInt(int64(aln.mapq_data.second_best.mate_alignment.soft_clipped), 10)))
			aux = append(aux, sam.Aux(xz))
		}
		xx := AuxifyString(auxXX, []byte("Match:"+strconv.FormatInt(int64(aln.mapq_data.second_best.matches), 10)+":Mismatches:"+strconv.FormatInt(int64(aln.mapq_data.second_best.mismatches), 10)+":Indels:"+strconv.FormatInt(int64(aln.mapq_data.second_best.indels), 10)+":soft_clipped:"+strconv.FormatInt(int64(aln.mapq_data.second_best.soft_clipped), 10)))
		aux = append(aux, sam.Aux(xx))
	}
}
