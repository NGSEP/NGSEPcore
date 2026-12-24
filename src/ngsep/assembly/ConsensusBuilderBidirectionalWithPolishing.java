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
package ngsep.assembly;

import java.util.ArrayList;
import java.util.List;
import java.util.logging.Logger;

import ngsep.alignments.ReadAlignment;
import ngsep.sequences.DNAMaskedSequence;
import ngsep.sequences.QualifiedSequence;
import ngsep.variants.CalledGenomicVariant;
import ngsep.variants.CalledSNV;

/**
 * 
 * @author Jorge Duitama
 *
 */
public class ConsensusBuilderBidirectionalWithPolishing implements ConsensusBuilder {
	
	private Logger log = Logger.getLogger(ConsensusBuilderBidirectionalWithPolishing.class.getName());
	public static final int DEF_NUM_THREADS = 1;
	
	private String sequenceNamePrefix = "Contig";
	private boolean skipSNVDetection = false;
	
	private int numThreads = DEF_NUM_THREADS;
	public Logger getLog() {
		return log;
	}

	public void setLog(Logger log) {
		this.log = log;
	}
	
	public String getSequenceNamePrefix() {
		return sequenceNamePrefix;
	}

	public void setSequenceNamePrefix(String sequenceNamePrefix) {
		this.sequenceNamePrefix = sequenceNamePrefix;
	}
	
	public int getNumThreads() {
		return numThreads;
	}

	public void setNumThreads(int numThreads) {
		this.numThreads = numThreads;
	}
	public boolean isSkipSNVDetection() {
		return skipSNVDetection;
	}
	public void setSkipSNVDetection(boolean skipSNVDetection) {
		this.skipSNVDetection = skipSNVDetection;
	}

	@Override
	public List<QualifiedSequence> makeConsensus(AssemblyGraph graph) {
		List<QualifiedSequence> consensusList = new ArrayList<QualifiedSequence>();
		List<AssemblyPath> paths = graph.getPaths(); 
		for(int i = 0; i < paths.size(); i++) {
			AssemblyPath path = paths.get(i);
			String sequenceName = ""+sequenceNamePrefix+"_"+(i+1);
			path.setPathId(i+1);
			path.setSequenceName(sequenceName);
			makeConsensus(graph, path);
			consensusList.add(new QualifiedSequence(sequenceName,new DNAMaskedSequence(path.getConsensus())));	
		}
		return consensusList;
	}

	public void makeConsensus(AssemblyGraph graph, AssemblyPath path ) {
		String sequenceName = path.getSequenceName();
		AssemblyPathReadsAligner aligner = new AssemblyPathReadsAligner();
		aligner.setLog(log);
		aligner.setBuildUnalignedReadRecords(false);
		aligner.calculateConsensus(path);
		List<ReadAlignment> alignments = aligner.alignPathReads(graph, path, numThreads);
		long time0 = System.currentTimeMillis();
		AssemblyPathVariantsDetector pathVD = new AssemblyPathVariantsDetector();
		pathVD.setLog(log);
		pathVD.setNumThreads(numThreads);
		pathVD.setSkipSNVDetection(skipSNVDetection);
		StringBuilder rawConsensus = new StringBuilder(path.getConsensus());
		for(ReadAlignment aln:alignments) aln.setSequenceName(sequenceName);
		List<CalledGenomicVariant> variants = pathVD.callVariants(sequenceName, path.getConsensus(), alignments);
		String consensusSequence = applyVariants(rawConsensus, variants);
		long time = (System.currentTimeMillis()-time0)/1000;
		log.info("Path "+path.getPathId()+" "+sequenceName+" Identified "+variants.size()+" total variants from read alignments. time: "+time);
		path.setConsensus(consensusSequence);
	}

	private String applyVariants(StringBuilder consensus, List<CalledGenomicVariant> variants) {
		//Correct SNV errors first
		correctSNVErrors(consensus, variants);
		StringBuilder polishedConsensus = new StringBuilder(consensus.length());
		int l = consensus.length();
		int nextPos = 1;
		int appliedVariants = 0;
		for(CalledGenomicVariant call:variants) {
			if(call.isUndecided()) continue;
			if(call.isHomozygousReference()) continue;
			String [] alleles = call.getAlleles();
			if(alleles.length==1) continue;
			appliedVariants++;
			if(nextPos<call.getFirst()) {
				//Fill haplotypes with non variant segment
				String segment = consensus.substring(nextPos-1, call.getFirst()-1);
				polishedConsensus.append(segment);
			}
			//The reconstructed consensus allele is the first alternative allele in the call
			polishedConsensus.append(alleles[1]);
			nextPos = call.getLast()+1;
		}
		if(nextPos<=l) {
			//Consensus end
			CharSequence nonVarLast = consensus.substring(nextPos-1);
			polishedConsensus.append(nonVarLast);
		}
		log.info("Applied "+appliedVariants+" variants");
		return polishedConsensus.toString();
	}
	private void correctSNVErrors(StringBuilder consensus, List<CalledGenomicVariant> variants) {
		for(CalledGenomicVariant call:variants) {
			if(call.isUndecided()) continue;
			if (call.isHomozygousReference()) continue;
			if (call.isHeterozygous()) continue;
			if (!(call instanceof CalledSNV)) continue;
			CalledSNV csnv = (CalledSNV)call;
			int pos = call.getFirst()-1;
			if(consensus.charAt(pos)!=csnv.getReferenceBase()) {
				log.warning("Inconsistent reference in variant call. Consensus: "+consensus.charAt(pos)+" variantRef: "+csnv.getReferenceBase());
				continue;
			}
			consensus.setCharAt(pos, csnv.getAlternativeBase());
		}
	}
}

