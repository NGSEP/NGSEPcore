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
import ngsep.discovery.AlignmentsPileupGenerator;
import ngsep.discovery.SingleSampleVariantPileupListener;
import ngsep.genome.ReferenceGenome;
import ngsep.sequences.QualifiedSequence;
import ngsep.variants.CalledGenomicVariant;

/**
 * @author Jorge Duitama
 */
public class AssemblyPathVariantsDetector {
	
	private Logger log = Logger.getAnonymousLogger();
	private int numThreads = 1;
	private boolean skipSNVDetection = false;
	
	
	
	public Logger getLog() {
		return log;
	}
	public void setLog(Logger log) {
		this.log = log;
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
	
	public List<CalledGenomicVariant> callIndels(String sequenceName, String consensus, List<ReadAlignment> alignments) {
		List<CalledGenomicVariant> allCalls = callVariants(sequenceName, consensus, alignments);
		List<CalledGenomicVariant> indels = new ArrayList<CalledGenomicVariant>();
		for(CalledGenomicVariant call:allCalls) {
			if(call.isSNV()) continue;
			indels.add(call);
		}
		return indels;
	}

	public List<CalledGenomicVariant> callVariants(String sequenceName, String consensus, List<ReadAlignment> alignments) {
		ReferenceGenome genome = new ReferenceGenome(new QualifiedSequence(sequenceName,consensus.toString()));
		AlignmentsPileupGenerator generator = new AlignmentsPileupGenerator();
		SingleSampleVariantPileupListener variantCaller = new SingleSampleVariantPileupListener();
		variantCaller.setGenome(genome);
		variantCaller.setLogErrorProbIndel(SingleSampleVariantPileupListener.DEF_LOG_ERROR_PROB_INDEL_ONT);
		variantCaller.setSkipSNVDetection(skipSNVDetection);
		generator.setLog(log);
		generator.setGenome(genome);
		generator.setMaxAlnsPerStartPos(0);
		generator.addListener(variantCaller);
		generator.setNumThreads(numThreads);
		generator.processAlignments(alignments);
		return variantCaller.getCalledVariants();
	}
}
