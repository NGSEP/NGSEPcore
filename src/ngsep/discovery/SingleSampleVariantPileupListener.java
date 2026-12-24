/*******************************************************************************
 * NGSEP - Next Generation Sequencing Experience Platform
 * Copyright 2016 Jorge Duitama
 *
 * This file is part of NGSEP.
 *
 *     NGSEP is free software: you can redistribute it and/or modify
 *     it under the terms of the GNU General Public License as published by
 *     the Free Software Foundation, either version 3 of the License, or
 *     (at your option) any later version.
 *
 *     NGSEP is distributed in the hope that it will be useful,
 *     but WITHOUT ANY WARRANTY; without even the implied warranty of
 *     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *     GNU General Public License for more details.
 *
 *     You should have received a copy of the GNU General Public License
 *     along with NGSEP.  If not, see <http://www.gnu.org/licenses/>.
 *******************************************************************************/
package ngsep.discovery;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;

import ngsep.genome.GenomicRegionSortedCollection;
import ngsep.genome.ReferenceGenome;
import ngsep.math.LogMath;
import ngsep.math.NumberArrays;
import ngsep.math.PhredScoreHelper;
import ngsep.sequences.DNASequence;
import ngsep.sequences.QualifiedSequence;
import ngsep.variants.CalledGenomicVariant;
import ngsep.variants.CalledGenomicVariantImpl;
import ngsep.variants.CalledSNV;
import ngsep.variants.GenomicVariant;
import ngsep.variants.GenomicVariantImpl;
import ngsep.variants.SNV;
import ngsep.variants.Sample;
import ngsep.variants.VariantCallReport;


public class SingleSampleVariantPileupListener implements PileupListener {
	
	public static final double DEF_HETEROZYGOSITY_RATE_DIPLOID = CountsHelper.DEF_HETEROZYGOSITY_RATE_DIPLOID;
	public static final double DEF_HETEROZYGOSITY_RATE_HAPLOID = CountsHelper.DEF_HETEROZYGOSITY_RATE_HAPLOID;
	public static final byte DEF_MAX_BASE_QS = CountsHelper.DEF_MAX_BASE_QS;
	public static final short DEF_MIN_QUALITY = 40;
	public static final String DEF_SAMPLE_ID = "Sample";
	public static final byte DEF_MIN_PLOIDY_POOL_ALGORITHM = 3;
	public static final double DEF_LOG_ERROR_PROB_INDEL_HQ = Math.log10(0.0001);
	public static final double DEF_LOG_ERROR_PROB_INDEL_ONT = Math.log10(0.01);
	public static final double DEF_LOG_ERROR_PROB_STR = Math.log10(0.01);
	
	private GenomicRegionSortedCollection<CalledGenomicVariant> calledVariants = new GenomicRegionSortedCollection<CalledGenomicVariant>();
	
	// Parameters 
	private ReferenceGenome genome;
	private double heterozygosityRate = DEF_HETEROZYGOSITY_RATE_DIPLOID;
	private boolean calcStrandBias = false;
	private byte maxBaseQS=DEF_MAX_BASE_QS; 
	private boolean ignoreLowerCaseRef = false;
	private boolean callEmbeddedSNVs = false;
	private short minQuality = DEF_MIN_QUALITY;
	private byte basesToIgnore5P = 0;
	private byte basesToIgnore3P = 0;
	private double logErrorProbIndel = DEF_LOG_ERROR_PROB_INDEL_HQ;
	private double logErrorProbSTR = DEF_LOG_ERROR_PROB_STR;
	
	// Parameters only for listener mode
	private GenomicRegionSortedCollection<GenomicVariant> inputVariants = new GenomicRegionSortedCollection<GenomicVariant>();
	private Sample sample = new Sample(DEF_SAMPLE_ID);
	private boolean skipSNVDetection = false;
	
	private static int posPrint = -1;
	
	public ReferenceGenome getGenome() {
		return genome;
	}
	public void setGenome(ReferenceGenome genome) {
		this.genome = genome;
	}
	
	public Sample getSample() {
		return sample;
	}
	public void setSample(Sample sample) {
		this.sample = sample;
	}
	public double getHeterozygosityRate() {
		return heterozygosityRate;
	}
	public void setHeterozygosityRate(double heterozygosityRate) {
		this.heterozygosityRate = heterozygosityRate;
	}
	/**
	 * @return the calcStrandBias
	 */
	public boolean isCalcStrandBias() {
		return calcStrandBias;
	}
	/**
	 * @param calcStrandBias the calcStrandBias to set
	 */
	public void setCalcStrandBias(boolean calcStrandBias) {
		this.calcStrandBias = calcStrandBias;
	}
	public byte getMaxBaseQS() {
		return maxBaseQS;
	}
	public void setMaxBaseQS(byte maxBaseQS) {
		this.maxBaseQS = maxBaseQS;
	}
	public boolean isIgnoreLowerCaseRef() {
		return ignoreLowerCaseRef;
	}
	public void setIgnoreLowerCaseRef(boolean ignoreLowerCaseRef) {
		this.ignoreLowerCaseRef = ignoreLowerCaseRef;
	}
	public boolean isCallEmbeddedSNVs() {
		return callEmbeddedSNVs;
	}
	public void setCallEmbeddedSNVs(boolean callEmbeddedSNVs) {
		this.callEmbeddedSNVs = callEmbeddedSNVs;
	}
	
	/**
	 * @return the minQuality
	 */
	public short getMinQuality() {
		return minQuality;
	}
	/**
	 * @param minQuality the minQuality to set
	 */
	public void setMinQuality(short minQuality) {
		this.minQuality = minQuality;
	}
	public byte getBasesToIgnore5P() {
		return basesToIgnore5P;
	}

	public void setBasesToIgnore5P(byte basesToIgnore5P) {
		this.basesToIgnore5P = basesToIgnore5P;
	}

	public byte getBasesToIgnore3P() {
		return basesToIgnore3P;
	}

	public void setBasesToIgnore3P(byte basesToIgnore3P) {
		this.basesToIgnore3P = basesToIgnore3P;
	}
	
	public double getLogErrorProbIndel() {
		return logErrorProbIndel;
	}
	public void setLogErrorProbIndel(double logErrorProbIndel) {
		this.logErrorProbIndel = logErrorProbIndel;
	}
	public double getLogErrorProbSTR() {
		return logErrorProbSTR;
	}
	public void setLogErrorProbSTR(double logErrorProbSTR) {
		this.logErrorProbSTR = logErrorProbSTR;
	}
	public List<GenomicVariant> getInputVariants() {
		return inputVariants.asList();
	}
	public void setInputVariants(GenomicRegionSortedCollection<GenomicVariant> inputVariants) {
		this.inputVariants = inputVariants;
	}
	public boolean isSkipSNVDetection() {
		return skipSNVDetection;
	}
	public void setSkipSNVDetection(boolean skipSNVDetection) {
		this.skipSNVDetection = skipSNVDetection;
	}
	public List<CalledGenomicVariant> getCalledVariants() {
		List<CalledGenomicVariant> filteredCalls = new ArrayList<CalledGenomicVariant>();
		String lastSeqName = null;
		int lastCovered = -1;
		for(CalledGenomicVariant var:calledVariants) {
			boolean sameSeq = var.getSequenceName().equals(lastSeqName); 
			if(sameSeq && var.getLast()<=lastCovered) {
				//Embedded variant
				if(!(var instanceof CalledSNV)) continue;
				if(callEmbeddedSNVs) var.setType(GenomicVariant.TYPE_EMBEDDED_SNV);
				else continue;
			}
			if(!sameSeq) lastCovered = -1;
			filteredCalls.add(var);
			lastSeqName = var.getSequenceName();
			lastCovered = Math.max(lastCovered, var.getLast());
		}
		return filteredCalls;
	}
	private GenomicRegionSortedCollection<GenomicVariant> seqInputVariants;
	@Override
	public void onPileup(PileupRecord pileup) {
		if(inputVariants.size()==0) {
			if(pileup.getPosition()==posPrint) System.out.println("STR: "+pileup.isSTR()+" span: "+pileup.getReferenceSpan()+" reads: "+pileup.getNumAlignments());
			String referenceAllele = SingleSampleVariantPileupListener.calculateReferenceAlleleDiscovery(pileup,genome,ignoreLowerCaseRef);
			if(referenceAllele == null) return;
			CalledGenomicVariant calledVar = discoverVariant(pileup, referenceAllele);
			if(calledVar!=null) {
				synchronized (calledVariants) {
					calledVariants.add(calledVar);
				}
				if(!calledVar.isSNV() && !calledVar.isUndecided() && !calledVar.isHomozygousReference()) {
					if(pileup.getPosition()==posPrint) System.out.println("Call: "+calledVar.getFirst()+" - "+calledVar.getLast()+" type "+calledVar.getType());
				}
			}
		} else {
			List<GenomicVariant> overlappingInputVars = seqInputVariants.findSpanningRegions(pileup.getSequenceName(), pileup.getPosition()).asList();
			for(GenomicVariant inputVariant:overlappingInputVars) {
				//if(pileup.getPosition()==posPrint) System.out.println("Pileup: "+pileup.getPosition()+" span: "+pileup.getReferenceSpan()+" variant "+inputVariant.getSequenceName()+":"+inputVariant.getFirst()+" pos: "+nextSIVIndex);
				if(inputVariant.getFirst()==pileup.getPosition()) {
					//The default sample is not used because read groups are not properly set
					CalledGenomicVariant calledVar = genotypeVariantSample(inputVariant, pileup, null, heterozygosityRate);
					//if(pileup.getPosition()==posPrint) System.out.println("Called variant genotype: "+calledVar.getIndexesCalledAlleles().length+" quality: "+calledVar.getGenotypeQuality());
					synchronized (calledVariants) {
						calledVariants.add(calledVar);
					}
				}
			}
		}
	}
	@Override
	public void onSequenceEnd(QualifiedSequence sequence) {
		
	}
	@Override
	public void onSequenceStart(QualifiedSequence sequence) {
		if(inputVariants.size()>0) seqInputVariants = inputVariants.getSequenceRegions(sequence.getName());
	}
	public void clear() {
		calledVariants.clear();
	}
	static String calculateReferenceAlleleDiscovery(PileupRecord pileup, ReferenceGenome genome, boolean ignoreLowerCaseRef) {
		int last = pileup.getPosition()+pileup.getReferenceSpan()-1;
		CharSequence seq = genome.getReference(pileup.getSequenceName(), pileup.getPosition(), last);
		if(seq == null) return null;
		String referenceAllele = seq.toString();
		if(ignoreLowerCaseRef && Character.isLowerCase(referenceAllele.charAt(0))) return null;
		referenceAllele = referenceAllele.toUpperCase();
		return referenceAllele;
	}
	/**
	 * 
	 * @param pileup
	 * @param variant Variant to discover and genotype. If null, the method tries to find a new variant given the genome and the pileup
	 * @return CalledGenomicVariant. New call of the given variant or new called variant if exists
	 */
	public CalledGenomicVariant discoverVariant(PileupRecord pileup, String referenceAllele) {
		
		if(pileup.getPosition()==posPrint) System.out.println("Processing pileup at "+pileup.getSequenceName()+":"+pileup.getPosition()+" span: "+pileup.getReferenceSpan()+" reference: "+referenceAllele+" reads: "+pileup.getNumAlignments());
		CalledGenomicVariant calledVar;
		if(referenceAllele.length()>1) {
			calledVar = discoverVariantWithSpan(pileup, referenceAllele);
		} else {
			if (!skipSNVDetection) calledVar = discoverSNV(pileup, referenceAllele.charAt(0));
			else return null;
		}
		if(pileup.getPosition()==posPrint && calledVar!=null) System.out.println("New candidate variant at "+calledVar.getSequenceName()+":"+calledVar.getFirst()+". Type: "+calledVar.getType()+" undecided: "+calledVar.isUndecided()+" homoref: "+calledVar.isHomozygousReference()+" quality: "+calledVar.getGenotypeQuality());
		//Ignore call if it is not variant with enough quality. To change if the genotype all function is brought back
		if(calledVar!=null && !passFiltersIndel(calledVar)) calledVar = null;
		if(calledVar != null) {
			calledVar.setSampleId(sample.getId());
			calledVar.updateAllelesCopyNumberFromCounts(sample.getNormalPloidy());
		}
		//System.out.println("Called variant at "+calledVar.getSequenceName()+":"+calledVar.getFirst()+" pileup variant type: "+pileup.getVariantType()+" variant type: "+calledVar.getType());
		if(pileup.getPosition()==posPrint && calledVar!=null) System.out.println("New variant at "+calledVar.getSequenceName()+":"+calledVar.getFirst()+". Type: "+calledVar.getType()+" quality: "+calledVar.getGenotypeQuality());
		if(pileup.getPosition()==posPrint && calledVar==null) System.out.println("No variant called at"+pileup.getSequenceName()+":"+pileup.getPosition());
		return calledVar;
	}
	
	public CalledGenomicVariant discoverSNV(PileupRecord pileup, char reference) {
		List<PileupAlleleCall> calls = pileup.getAlleleCalls(1,(String)null);
		calls = filterCalls(pileup, calls,basesToIgnore5P,basesToIgnore3P,true);
		CountsHelper helperSNV = CountsHelper.calculateCountsSNV(calls, maxBaseQS, 0.5);
		if(pileup.getPosition()==posPrint) System.out.println("Callin SNVs at "+pileup.getSequenceName()+":"+pileup.getPosition()+" Calls: "+pileup.getNumAlignments()+" helper counts: "+helperSNV.getTotalCount());
		short ploidy = sample.getNormalPloidy();
		if(ploidy<DEF_MIN_PLOIDY_POOL_ALGORITHM) {
			return  VariantDiscoverySNVQAlgorithm.discoverSNV(helperSNV, pileup.getSequenceName(), pileup.getPosition(), reference, heterozygosityRate, calcStrandBias);
		} else {
			GenomicVariant variant = createSNVVariantPool(pileup, helperSNV, reference, 0.5/(double)sample.getNormalPloidy());
			if(variant == null) return null;
			CalledGenomicVariant call = genotypeVariantPool(variant, ploidy, calls, heterozygosityRate);
			if(variant.isBiallelic()) return call;
			if(call.isUndecided() || call.isHomozygousReference()) return null;
			byte [] indexes = call.getIndexesCalledAlleles();
			if(indexes.length>2) return call;
			if(indexes.length==2 && indexes[0]!=0) return call;
			Set<String> newAlleles = new LinkedHashSet<String>();
			newAlleles.add(variant.getReference());
			newAlleles.addAll(Arrays.asList(call.getCalledAlleles()));
			variant = makeNewVariant(variant, newAlleles);
			return genotypeVariantPool(variant, ploidy, calls, heterozygosityRate);
		}
	}
	
	public static List<PileupAlleleCall> filterCalls(PileupRecord pileup, List<PileupAlleleCall> calls, byte ignore5P, byte ignore3P, boolean filterCloseIndel) {
		List<PileupAlleleCall> answer = new ArrayList<PileupAlleleCall>(calls.size());
		for(PileupAlleleCall call:calls) {
			//Filter calls close to indel calls
			if(filterCloseIndel && call.getCloseIndel()!=null) continue;
			//Filter starts and ends according to parameters
			int start = call.getStartAlignedRead();
			int end = start+call.length();
			int rl = call.getReadLength();
			int diffEnd = rl-end;
			if(call.isNegativeStrand()) {
				if(start < ignore3P || diffEnd < ignore5P) continue;
			} else {
				if(start < ignore5P || diffEnd < ignore3P) continue;
			}
			//Filter starts and ends for indel pileups
			int refSpan = pileup.getReferenceSpan();
			int minBp = Math.min(10, 3*(refSpan-1));
			if(pileup.getPosition()==posPrint) System.out.println("Next call: "+call.getAlleleString()+" minBp: "+minBp+" start: "+start+" end: "+end+" rl: "+rl+" diffEnd: "+diffEnd);
			if(start<minBp) continue;
			if(diffEnd<minBp) continue;
			
			
			answer.add(call);
		}
		return answer;
	}
	private CalledGenomicVariant discoverVariantWithSpan(PileupRecord pileup, String referenceAllele) {
		List<PileupAlleleCall> calls = pileup.getAlleleCalls(referenceAllele.length(),(String)null);
		calls = filterCalls(pileup, calls,basesToIgnore5P,basesToIgnore3P,false);
		AlleleCallClustersBuilder acBuilder = new AlleleCallClustersBuilder(pileup.getSequenceName(),pileup.getPosition());
		String [] alleles =  acBuilder.clusterAlleleCalls(pileup, calls, referenceAllele, maxBaseQS);
		CalledGenomicVariant calledVar = discoverIndel(pileup, alleles, calls); 
		//Ignore call if it is not variant with enough information to reject the reference allele
		if(calledVar!=null && !passFiltersIndel(calledVar)) calledVar = null;
		if(!pileup.isSTR() && calledVar==null) {
			//Try SNV if the indel alleles were not good to make a call
			calledVar = discoverSNV(pileup, referenceAllele.charAt(0));
		}
		return calledVar;
	}
	
	private boolean passFiltersIndel(CalledGenomicVariant calledVar) {
		if(calledVar.isUndecided()) return false;
		if(calledVar.isHomozygousReference()) return false;
		boolean checkQuality = calledVar.getLast()-calledVar.getFirst()<5;
		
		byte [] calledAlleles = calledVar.getIndexesCalledAlleles();
		for(int i=0;i<calledAlleles.length && !checkQuality;i++) {
			if(calledAlleles[i]==0) checkQuality=true;
		}
		if(checkQuality && calledVar.getVariantQS()<minQuality) return false;
		return true;
	}
	
	private CalledGenomicVariant discoverIndel(PileupRecord pileup, String [] alleles, List<PileupAlleleCall> calls) {
		double logErrorProbIndel = calculateErrorProbIndel(pileup.isSTR());
		CountsHelper helper = CountsHelper.calculateCountsIndel(alleles, calls, maxBaseQS, 0.5, logErrorProbIndel, pileup.getPosition()==posPrint);
		short ploidy = sample.getNormalPloidy();
		if(ploidy<DEF_MIN_PLOIDY_POOL_ALGORITHM) {
			return VariantDiscoverySNVQAlgorithm.callIndel(pileup, helper, null, heterozygosityRate, calcStrandBias);
		} else {
			GenomicVariant indel = createIndelVariantPool(pileup, helper);
			if(indel == null || allelesSameLength(indel.getAlleles())) return null;
			CalledGenomicVariant call = genotypeVariantPool(indel, ploidy, calls, heterozygosityRate);
			if(indel.isBiallelic()) return call;
			if(call.isUndecided() || call.isHomozygousReference()) return null;
			byte [] indexes = call.getIndexesCalledAlleles();
			if(indexes.length>2) return call;
			if(indexes.length==2 && indexes[0]!=0) return call;
			Set<String> newAlleles = new LinkedHashSet<String>();
			newAlleles.add(indel.getReference());
			newAlleles.addAll(Arrays.asList(call.getCalledAlleles()));
			indel = makeNewVariant(indel, newAlleles);
			if(indel == null || allelesSameLength(indel.getAlleles())) return null;
			return genotypeVariantPool(indel, ploidy, calls, heterozygosityRate);
		}
	}
	private double calculateErrorProbIndel(boolean str) {
		if(str) return logErrorProbSTR;
		return logErrorProbIndel;
	}
	public static GenomicVariant createSNVVariantPool(PileupRecord pileup, CountsHelper helper, char reference, double minAlleleDepthFrequency) {
		if(helper.getTotalCount()==0) {
			return null;
		}
		int refIdx = DNASequence.BASES_STRING.indexOf(reference);
		if(refIdx<0) {
			//N reference can in principle be handled but it generates  many non variant sites
			return null;
		}
		//Simple method based on relative counts to gather alleles.
		int [] counts = helper.getCounts();
		if(pileup.getPosition()==posPrint) System.out.println("Counts: "+counts[0]+" "+counts[1]+" "+counts[2]+" "+counts[3]);
		int sum = NumberArrays.getSum(counts); 
		double minCount = Math.max(1, minAlleleDepthFrequency*sum);
		if(pileup.getPosition()==posPrint) System.out.println("Refidx: "+refIdx+" sum: "+sum);
		boolean [] allelesSupported = new boolean [ counts.length];
		List<String> alleles = new ArrayList<>();
		alleles.add(DNASequence.BASES_ARRAY[refIdx]);
		for(int i=0;i<counts.length;i++) {
			allelesSupported[i]= counts[i] >= minCount;
			if(allelesSupported[i] && i!=refIdx) {
				alleles.add(DNASequence.BASES_ARRAY[i]);
			}
		}
		if(pileup.getPosition()==posPrint) System.out.println("Alleles: "+alleles);
		GenomicVariant variant = null;
		if(alleles.size()==2) {
			variant = new SNV(pileup.getSequenceName(), pileup.getPosition(), reference, alleles.get(1).charAt(0));
			variant.setType(GenomicVariant.TYPE_BIALLELIC_SNV);
		} else if (alleles.size()>2){
			//Perform genotyping until two alleles remain or all alleles have enough support in at least one sample
			variant = new GenomicVariantImpl(pileup.getSequenceName(), pileup.getPosition(), alleles);
			variant.setType(GenomicVariant.TYPE_MULTIALLELIC_SNV);
		}
		return variant;
	}
	public static GenomicVariant createIndelVariantPool(PileupRecord pileup, CountsHelper helperIndel) {
		List<String> alleles = helperIndel.getAllelesList();
		if(alleles.size() == 1) return null;
		if(helperIndel.getTotalCount()==0) return null;
		return new GenomicVariantImpl(pileup.getSequenceName(),pileup.getPosition(),alleles);
	}
	public static boolean allelesSameLength(String[] alleles) {
		int l = alleles[0].length();
		for(String allele:alleles) {
			if(allele.length()!=l) return false;
		}
		return true;
	}
	public static GenomicVariant makeNewVariant(GenomicVariant variant, Set<String> newAlleles) {
		if(variant.getFirst()==posPrint) System.out.println("Recoding alleles for "+variant.getFirst()+" alleles: "+Arrays.asList(variant.getAlleles()));
		List<String> alleles = new ArrayList<>(newAlleles.size());
		String reference = variant.getReference(); 
		alleles.add(reference);
		for(String allele:newAlleles) {
			if(!allele.equals(reference)) alleles.add(allele);
		}
		if(variant.getFirst()==posPrint) System.out.println("New alleles: "+alleles);
		if(variant.isSNV() && alleles.size()==2) {
			return new SNV(variant.getSequenceName(), variant.getFirst(), reference.charAt(0), alleles.get(1).charAt(0));
		}
		return new GenomicVariantImpl(variant.getSequenceName(), variant.getFirst(), alleles);
	}
	
	public CalledGenomicVariant genotypeVariantSample(GenomicVariant variant, PileupRecord pileup,  Sample sample, double h) {
		String referenceAllele = variant.getReference();
		short ploidy = (sample!=null?sample.getNormalPloidy():this.sample.getNormalPloidy());
		CalledGenomicVariant calledVar = null;
		List<PileupAlleleCall> calls = pileup.getAlleleCalls(referenceAllele.length(),(sample!=null?sample.getReadGroups():null));
		if(variant.isSNV()) {
			CountsHelper helperSNV = CountsHelper.calculateCountsSNV(calls, maxBaseQS, 0.5);
			if(ploidy>=DEF_MIN_PLOIDY_POOL_ALGORITHM) {
				CalledGenomicVariantImpl calledVarI = genotypeVariantPool(variant, ploidy, calls, h);
				calledVarI.setAllCounts(helperSNV.getCounts());
				calledVar = calledVarI;
			} else {
				if(variant.getFirst()==posPrint) helperSNV.printProbs(helperSNV.getLogConditionalProbs(), false);
				calledVar = VariantDiscoverySNVQAlgorithm.genotypeSNV(variant, helperSNV, h, false);
				calledVar.updateAllelesCopyNumberFromCounts(ploidy);
			}
		} else {
			if(ploidy>=DEF_MIN_PLOIDY_POOL_ALGORITHM) {
				calledVar = genotypeVariantPool(variant, ploidy, calls, h);
			} else {
				double logErrorProbIndel = calculateErrorProbIndel(variant.getType()==GenomicVariant.TYPE_STR);
				CountsHelper helperIndel = CountsHelper.calculateCountsIndel(variant.getAlleles(), calls, maxBaseQS, 0.5, logErrorProbIndel, variant.getFirst()==posPrint);
				if(variant.getFirst()==posPrint) helperIndel.printProbs(helperIndel.getLogConditionalProbs(), false);
				calledVar = VariantDiscoverySNVQAlgorithm.callIndel(pileup, helperIndel, variant, h, false);
				calledVar.updateAllelesCopyNumberFromCounts(ploidy);
			}
		}
		if(calledVar==null) calledVar = new CalledGenomicVariantImpl(variant, new byte[0]);
		else if(minQuality>calledVar.getGenotypeQuality()) calledVar.makeUndecided();
		calledVar.setSampleId(sample!=null?sample.getId():this.sample.getId());		
		return calledVar;
	}
	
	/**
	 * Simple algorithm based on pool thresholds to genotype a variant in a pool
	 * @param variant to genotype
	 * @param sample to genotype as a pool
	 * @param ploidy
	 * @param calls
	 * @param h prior heterozygosity rate
	 * @return CalledGenomicVariantImpl Genotype call for the given pool at the given variant
	 */
	private CalledGenomicVariantImpl genotypeVariantPool(GenomicVariant variant, short haplotypes, List<PileupAlleleCall> calls, double h) {
		double step = 1.0/(double)haplotypes;
		List<Byte> selectedAlleles = new ArrayList<Byte>();
		String [] alleles = variant.getAlleles();
		//Calculate counts for different hypotheses of heterozygosity
		//TODO: Make it more smart based on total read depth
		List<Double> freqs = new ArrayList<Double>();
		List<CountsHelper> helpers = new ArrayList<CountsHelper>();
		for(double freq = step;freq<0.51;freq+=step) {
			freqs.add(freq);
			double logErrorProbIndel = calculateErrorProbIndel(variant.getType()==GenomicVariant.TYPE_STR);
			if(variant.isSNV()) helpers.add(CountsHelper.calculateCountsGTSNV(alleles, calls, maxBaseQS, freq));
			else helpers.add(CountsHelper.calculateCountsIndel(alleles, calls, maxBaseQS, freq, logErrorProbIndel, variant.getFirst()==posPrint));
		}
		if(variant.getFirst()==posPrint) System.out.println("Frequencies: "+freqs+" helpers: "+helpers.size());
		//Select the first to obtain counts and most frequent allele
		CountsHelper helper = helpers.get(0);
		if(variant.getFirst()==posPrint) {
			System.out.println("Conditionals first helper");
			helper.printProbs(helper.getLogConditionalProbs(), false);
		}
		int [] counts = helper.getCounts();
		int idxMajorAllele = NumberArrays.getIndexMaximum(counts);
		if(variant.getFirst()==posPrint) {
			System.out.println("Alleles: "+Arrays.asList(alleles)+" max index: "+idxMajorAllele);
			for (int i=0;i<alleles.length;i++) System.out.println("Count allele "+alleles[i]+" : "+counts[i]);
		}
		if(counts[idxMajorAllele]<haplotypes) {
			CalledGenomicVariantImpl undecided = new CalledGenomicVariantImpl(variant, new byte[0]);
			undecided.updateAllelesCopyNumberFromCounts(haplotypes);
			return undecided;
		}
		//Save most frequent allele
		selectedAlleles.add((byte)idxMajorAllele);
		//Calculate priors
		double logPriorHetero = Math.log10(h);
		double logPriorHomo = Math.log10((1-h));
		int numHypotheses = helpers.size()+1;
		double [] terms = new double[numHypotheses];
		double termHomozygous = LogMath.logProduct(helper.getLogConditionalProbs()[idxMajorAllele][idxMajorAllele],logPriorHomo);
		if(variant.getFirst()==posPrint) System.out.println("Term homozygous: "+termHomozygous);
		double maxHetPosterior = 0;
		double minHomoPosterior = 1;
		int maxFreqIdx = 0;
		double maxFreq = 0;
		byte maxAltAllele = -1;
		for(byte i=0;i<alleles.length;i++) {
			if (i==idxMajorAllele) continue;
			//Recover conditional different hypothesis
			terms[0] = termHomozygous;
			for(int j=0;j<freqs.size();j++) {
				CountsHelper helperF = helpers.get(j);
				terms[j+1] = LogMath.logProduct(helperF.getLogConditionalProbs()[idxMajorAllele][i],logPriorHetero);
				if(variant.getFirst()==posPrint) {
					//System.out.println("Log conditionals freq: "+freqs.get(j));
					//helperF.printProbs(helperF.getLogConditionalProbs(), false);
					System.out.println("Frequency: "+freqs.get(j)+" term heterozygous: "+terms[j+1]);
				}
			}
			CountsHelper.calculatePosteriorProbabilities(terms);
			int idxMax = NumberArrays.getIndexMaximum(terms);
			if(idxMax==0) {
				minHomoPosterior = Math.min(minHomoPosterior, terms[0]);
			} else if(maxAltAllele==-1 || maxHetPosterior<terms[idxMax]) {
				maxHetPosterior = terms[idxMax];
				maxFreqIdx = idxMax-1;
				maxFreq = freqs.get(maxFreqIdx);
				maxAltAllele = i;
			}
		}
		if(maxAltAllele!=-1) selectedAlleles.add((byte)maxAltAllele);
		Collections.sort(selectedAlleles);
		byte [] calledAlleles = new byte [selectedAlleles.size()];
		
		for(int i =0;i<selectedAlleles.size();i++) {
			calledAlleles[i] = selectedAlleles.get(i);
		}
		CalledGenomicVariantImpl call = new CalledGenomicVariantImpl(variant, calledAlleles);
		call.setTotalReadDepth(helper.getTotalCount());
		short [] acn = new short [alleles.length];
		Arrays.fill(acn, (short)0);
		if(maxAltAllele==-1) {
			//Homozygous genotype call
			call.setGenotypeQuality(PhredScoreHelper.calculatePhredScore(1-minHomoPosterior));
			acn[idxMajorAllele] = haplotypes;
		} else {
			//Heterozygous genotype call
			helper = helpers.get(maxFreqIdx);
			double [] posteriors = helper.getPosteriorProbabilities(h,idxMajorAllele);
			if(variant.getFirst()==posPrint) System.out.println("Posterior homo: "+posteriors[idxMajorAllele]+" posterior het: "+posteriors[maxAltAllele]);
			call.setGenotypeQuality(PhredScoreHelper.calculatePhredScore(1-posteriors[maxAltAllele]));
			short altCN = (short) Math.round(maxFreq*haplotypes);
			if(altCN==0) altCN++;
			else if (altCN == haplotypes) altCN--;
			acn[maxAltAllele] = altCN;
			acn[idxMajorAllele] = (short) (haplotypes-altCN);
		}
		call.setAllelesCopyNumber(acn);
		VariantCallReport report = new VariantCallReport(alleles, counts, helper.getLogConditionalProbs());
		call.setCallReport(report);
		
		return call;
	}

}
