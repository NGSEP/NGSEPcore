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
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.logging.Logger;

import ngsep.alignments.UngappedSearchHitsCluster;
import ngsep.genome.ReferenceGenome;
import ngsep.alignments.LongReadsUngappedSearchHitsClusterAligner;
import ngsep.alignments.MinimizersUngappedSearchHitsClustersFinder;
import ngsep.alignments.ReadAlignment;
import ngsep.alignments.ReadAlignment.Platform;
import ngsep.alignments.ReadAlignmentPositionComparator;
import ngsep.alignments.ReadsAligner;
import ngsep.main.ThreadPoolManager;
import ngsep.sequences.DNAMaskedSequence;
import ngsep.sequences.DNASequence;
import ngsep.sequences.KmersExtractor;
import ngsep.sequences.QualifiedSequence;
import ngsep.sequences.ShortKmerCodesSampler;
import ngsep.variants.GenomicVariant;

/**
 * @author Jorge Duitama
 */
public class AssemblyPathReadsAligner {
	private Logger log = Logger.getLogger(AssemblyPathReadsAligner.class.getName());
	private static Runtime runtime = Runtime.getRuntime();
	private boolean haploid = true;
	private boolean buildUnalignedReadRecords = false;
	private ShortKmerCodesSampler codesSampler = new ShortKmerCodesSampler();
	
	
	public Logger getLog() {
		return log;
	}
	public void setLog(Logger log) {
		this.log = log;
		//factory.setLog(log);
	}
	
	
	
	public boolean isHaploid() {
		return haploid;
	}
	public void setHaploid(boolean haploid) {
		this.haploid = haploid;
	}
	
	
	public boolean isBuildUnalignedReadRecords() {
		return buildUnalignedReadRecords;
	}
	public void setBuildUnalignedReadRecords(boolean buildUnalignedReadRecords) {
		this.buildUnalignedReadRecords = buildUnalignedReadRecords;
	}
	public void calculateConsensus(AssemblyPath path) {
		int debugIdx = -1;
		int n = path.getPathLength();
		int pathIdx = path.getPathId();
		long time0 = System.currentTimeMillis();
		long usedMemory = (runtime.totalMemory()-runtime.freeMemory())/1000000;
		log.info("Building consensus for path "+pathIdx+" "+path.getSequenceName()+" with length: "+n+" Memory (Mbp): "+usedMemory);
		List<AssemblyEdge> edges = path.getEdges();
		Map<Integer,Integer> pathVerticesEnds = new HashMap<Integer, Integer>();
		StringBuilder rawConsensus = new StringBuilder();
		AssemblyVertex lastVertex = path.getVertexLeft();
		//Build consensus first
		LongReadsUngappedSearchHitsClusterAligner aligner = new LongReadsUngappedSearchHitsClusterAligner(LongReadsUngappedSearchHitsClusterAligner.ALIGNMENT_ALGORITHM_DYNAMIC_KMERS);
		for(int j = 0; j < n; j++) {
			AssemblyEdge edge = edges.get(j);
			AssemblyVertex nextVertex = edge.getConnectingVertex(lastVertex);
			if(nextVertex == null) throw new RuntimeException("Inconsistency found in path. Previous vertex: "+lastVertex+" edge: "+edge);
			if(j == 0) {
				CharSequence seq = lastVertex.getRead().getCharacters();
				boolean reverse = !lastVertex.isStart();
				if(reverse) seq = DNAMaskedSequence.getReverseComplement(seq);
				pathVerticesEnds.put(lastVertex.getSequenceIndex(), seq.length());
				rawConsensus.append(seq);
				if(pathIdx == debugIdx) System.err.println("Added sequence: "+lastVertex.getRead().getName()+" reverse: "+reverse+" length: "+seq.length());
			} else if(!edge.isSameSequenceEdge()) {
				// Augment consensus with the next path read
				QualifiedSequence nextRead = nextVertex.getRead();
				CharSequence nextPathSequence = nextRead.getCharacters();
				boolean reverse = !nextVertex.isStart();
				if(reverse) nextPathSequence = DNAMaskedSequence.getReverseComplement(nextPathSequence);
				//if (rawConsensus.length()>490000 && rawConsensus.length()<530000) printAllOverlappingSeqs(graph,path,j,vertexPreviousEdge);
				if(pathIdx == debugIdx) System.err.println("Aligning next path read "+nextRead.getName()+". length1: "+nextRead.getLength()+" length2: "+nextPathSequence.length()+" Reverse "+reverse+ " edge: "+edge);
				int startSuffixConsensus = Math.max(0, rawConsensus.length()-edge.getOverlap()-100);
				//Map<Integer, Long> kmersSubject = kmerCodesTable.computeSequenceCodesAsMap(rawConsensus.toString(), startSuffixConsensus, rawConsensus.length());
				Map<Integer, Long> kmersSubject = KmersExtractor.extractDNAKmerCodesAsMap(rawConsensus, ShortKmerCodesSampler.DEF_KMER_LENGTH, startSuffixConsensus,rawConsensus.length());
				Map<Long,List<Integer>> reverseKmersSubject = MinimizersUngappedSearchHitsClustersFinder.calculateReverseList(kmersSubject);
				int startSegmentQuery = 0;
				//int endSegmentQuery = Math.min(nextPathSequence.length(), 2*edge.getOverlap());
				int endSegmentQuery = Math.min(nextPathSequence.length(), edge.getOverlap());
				String segmentQuery = nextPathSequence.subSequence(startSegmentQuery, endSegmentQuery).toString();
				if(pathIdx == debugIdx) System.err.println("Sequence length: "+nextPathSequence.length()+" subject length: "+rawConsensus.length()+" length segment to align: "+segmentQuery.length());
				ReadAlignment alnRead = alignRead(aligner, pathIdx, rawConsensus, segmentQuery, reverseKmersSubject);
				int startRemove = -1;
				int startSuffixQuery;
				if(alnRead!=null) {
					alnRead.setReadName(nextVertex.getRead().getName());
					int posAlnRead = segmentQuery.length()-1-alnRead.getSoftClipEnd();
					int lastPosSubject = alnRead.getReferencePositionAlignedRead(posAlnRead);
					int tailSubject = rawConsensus.length()-lastPosSubject-1;
					if(pathIdx == debugIdx) System.err.println("Sequence length: "+nextPathSequence.length()+" subject length: "+rawConsensus.length()+" Soft clip end: "+alnRead.getSoftClipEnd()+" pos aln: "+posAlnRead+" pos subject: "+lastPosSubject+" tail: "+tailSubject+" aln: "+alnRead);
					//if(alnRead.getSoftClipEnd()>0 && lastPosSubject>=0 && tailSubject>50) System.err.println("Large subject tail not aligned. Tail length "+tailSubject+" new sequence suffix: "+(lastPosSubject+1)+" Next path alignment: "+alnRead+" Tail of subject: "+rawConsensus.substring(lastPosSubject+1)+" end read: "+nextPathSequence.subSequence(posAlnRead+1, nextPathSequence.length()));
					//Just in case cycle but if the read aligns this should not enter
					while(posAlnRead>0 && lastPosSubject<0) {
						if(pathIdx == debugIdx && j<10) System.err.println("Negative pos subject: "+lastPosSubject+" for read position: "+posAlnRead+" read length: "+nextPathSequence.length());
						posAlnRead--;
						lastPosSubject = alnRead.getReferencePositionAlignedRead(posAlnRead);
						tailSubject = rawConsensus.length()-lastPosSubject-1;
					}
					if(lastPosSubject>=0) {
						startSuffixQuery = startSegmentQuery + posAlnRead + 1;
						int suffixLength = nextPathSequence.length()-startSuffixQuery;
						if(tailSubject>0 && 2*tailSubject<suffixLength) {
							//Replace tail with new read end
							startRemove = lastPosSubject+1;
						} else if (tailSubject<suffixLength) {
							startSuffixQuery+=tailSubject;
						} else {
							startSuffixQuery = nextPathSequence.length();
						}
					} else {
						startSuffixQuery = edge.getOverlap();
					}
					if(pathIdx == debugIdx && j<10) System.err.println("Calculated start new suffix from alignment: "+startSuffixQuery );
				} else {
					//if(pathIdx == debugIdx && j<10) System.err.println("WARN: Consensus backbone read "+nextVertex.getRead().getName()+" did not align to last consensus. Using overlap: "+edge.getOverlap());
					System.err.println("WARN: Consensus backbone read "+nextVertex.getRead().getName()+" with length: "+nextPathSequence.length()+" did not align to last consensus. Consensus length: "+rawConsensus.length()+" Consensus suffix length "+(rawConsensus.length()-startSuffixConsensus)+" Query segment length: "+segmentQuery.length()+". Using overlap: "+edge.getOverlap());
					startSuffixQuery = edge.getOverlap();
					
				}
				if(pathIdx == debugIdx && j<10) System.err.println("Start suffix: "+startSuffixQuery+" next seq len: "+nextPathSequence.length()+" start remove previous: "+startRemove);
				if(startSuffixQuery<nextPathSequence.length()) {
					String remainingSegment = nextPathSequence.subSequence(startSuffixQuery, nextPathSequence.length()).toString();
					if(pathIdx == debugIdx) System.err.println("Enlarging consensus. Current length: "+rawConsensus.length()+" remove from: "+startRemove+" SeqName: "+nextRead.getName()+" length: "+nextPathSequence.length()+" Start segment: "+startSuffixQuery+" length segment: "+remainingSegment.length());
					if(startRemove>0) rawConsensus.delete(startRemove, rawConsensus.length());
					rawConsensus.append(remainingSegment.toUpperCase());
				}
				pathVerticesEnds.put(nextVertex.getSequenceIndex(), rawConsensus.length());
			}
			lastVertex = nextVertex;
		}
		path.setConsensus(rawConsensus.toString());
		path.setPathVerticesConsensusEnds(pathVerticesEnds);
		long time = (System.currentTimeMillis()-time0)/1000;
		log.info("Consensus built for path "+pathIdx+". Length: "+rawConsensus.length()+" time: "+time+" Memory (Mbp): "+usedMemory);
		
	}
	
	public List<ReadAlignment> alignPathReads(AssemblyGraph graph, AssemblyPath path, int numThreads) {
		int debugIdx = -1;
		long time0 = System.currentTimeMillis();
		int n = path.getPathLength();
		int pathIdx = path.getPathId();
		List<ReadAlignment> alignedReads = new ArrayList<ReadAlignment>();
		List<ReadAlignment> alignedEmbedded = new ArrayList<ReadAlignment>();
		String consensus = path.getConsensus();
		Map<Integer, Long> kmersSubject = codesSampler.computeSequenceCodesAsMap(consensus, 0, consensus.length());
		Map<Long,List<Integer>> reverseKmersSubject = MinimizersUngappedSearchHitsClustersFinder.calculateReverseList(kmersSubject);
		List<AssemblyEdge> edges = path.getEdges();
		int totalReads = 0;
		long usedMemory = (runtime.totalMemory()-runtime.freeMemory())/1000000;
		
		
		ThreadPoolManager poolAlign = new ThreadPoolManager(numThreads, Math.max(numThreads, 1000));
		AssemblyVertex lastVertex = path.getVertexLeft();
		for(int j = 0; j < n; j++) {
			AssemblyEdge edge = edges.get(j);
			AssemblyVertex nextVertex = edge.getConnectingVertex(lastVertex);
			if ((j+1)%500==0) {
				usedMemory = (runtime.totalMemory()-runtime.freeMemory())/1000000000;
				log.info("Path "+pathIdx+". Aligning. Processed path edges: "+(j+1)+" of "+n+" alignments: "+alignedReads.size()+" Memory (Gbp): "+usedMemory);
			}
			if(!edge.isSameSequenceEdge()) {
				lastVertex = nextVertex;
				continue;		
			}
			//Align to consensus next path read and its embedded sequences
			int readIndex = lastVertex.getSequenceIndex();
			QualifiedSequence read = lastVertex.getRead(); 
			CharSequence seq = read.getCharacters();
			boolean reverse = !lastVertex.isStart();
			if(reverse) seq = DNASequence.getReverseComplement(seq);
			
			totalReads++;
			//Synchronic call to align backbone read ends
			ReadAlignment alnRead = alignReadProcess(pathIdx, consensus, reverseKmersSubject, readIndex, read.getName(), seq, reverse, 0,consensus.length());
			if(alnRead!=null) alignedReads.add(alnRead);
			if(pathIdx == debugIdx) System.out.println("Consensus length: "+consensus.length()+" Next path read: "+read.getName()+" length: "+seq.length()+" alignment: "+alnRead);
			
			if(alnRead!=null && !alnRead.isReadUnmapped()) {
				int startConsensusPathVertex = alnRead.getFirst()-alnRead.getSoftClipStart();
				//int endConsensusPathVertex = alnRead.getLast()+alnRead.getSoftClipEnd();
				List<AssemblyEmbedded> embeddedList = graph.getAllEmbedded(readIndex);
				//List<AssemblyEmbedded> embeddedList = graph.getEmbeddedByHostId(vertexPreviousEdge.getSequenceIndex());
				for(AssemblyEmbedded embedded:embeddedList) {
					QualifiedSequence embeddedRead = embedded.getRead(); 
					CharSequence embeddedSeq = embeddedRead.getCharacters();
					boolean reverseE = (reverse!=embedded.isReverse());
					if(reverseE) embeddedSeq = DNAMaskedSequence.getReverseComplement(embeddedSeq);
					int startConsensusEmbedded = startConsensusPathVertex+embedded.getHostStart();
					int endConsensusEmbedded = startConsensusPathVertex+embedded.getHostEnd();
					if(reverse) {
						startConsensusEmbedded = startConsensusPathVertex+(seq.length()-embedded.getHostEnd());
						endConsensusEmbedded = startConsensusPathVertex+(seq.length()-embedded.getHostStart());
					}
					//if(embedded.getSequenceId()==1940) System.out.println("Consensus length: "+rawConsensus.length()+" limits: "+startConsensus+" "+endConsensus+" reverseEmb: "+reverseE+" host: "+readIndex+" "+read.getName()+" Reverse host: "+reverse+" rel: "+embedded);
					totalReads++;
					
					try {
						final int s = startConsensusEmbedded;
						final int e = endConsensusEmbedded;
						CharSequence q = embeddedSeq;
						final int posEmbedded = alignedEmbedded.size();
						alignedEmbedded.add(null);
						poolAlign.queueTask(()->alignedEmbedded.set(posEmbedded, alignReadProcess(pathIdx, consensus, reverseKmersSubject, embedded.getSequenceId(), embeddedRead.getName(), q, reverseE, s, e)));
					} catch (InterruptedException e) {
						//TODO: Better handling
						e.printStackTrace();
					}
					//if (totalReads%1000==0) log.info("Path "+pathIdx+". Aligning. Processed reads: "+totalReads+" alignments: "+alignedReads.size()+" unaligned: "+unalignedReadIds.size());
				}
			} else {
				List<AssemblyEmbedded> embeddedList = graph.getAllEmbedded(readIndex);
				if(pathIdx == debugIdx) System.err.println("WARN: Unaligned consensus backbone read "+nextVertex.getRead().getName()+" to final consensus. Unaligned embedded reads: "+embeddedList.size());
				if (buildUnalignedReadRecords) {
					for(AssemblyEmbedded embedded:embeddedList) {
						QualifiedSequence seqEmb = graph.getSequence(embedded.getSequenceId());
						ReadAlignment unalignedReadRecord = buildUnalignedReadRecord(embedded.getSequenceId(),seqEmb.getName(),seqEmb.getCharacters());
						synchronized (alignedReads) {
							alignedReads.add(unalignedReadRecord);
						}
					}
				}	
			}
			lastVertex = nextVertex;
		}
		try {
			poolAlign.terminatePool();
		} catch (InterruptedException e) {
			// TODO Better handling
			e.printStackTrace();
		}
		for(ReadAlignment aln:alignedEmbedded) {
			if(aln!=null) alignedReads.add(aln);
		}
		alignedReads.addAll(alignInternalPaths(graph, path,numThreads));
		Collections.sort(alignedReads, ReadAlignmentPositionComparator.getInstance() );
		usedMemory = (runtime.totalMemory()-runtime.freeMemory())/1000000;
		long time = (System.currentTimeMillis()-time0)/1000;
		log.info("Processed path "+pathIdx+". Length: "+path.getPathLength()+" Total reads: "+totalReads+" alignments: "+alignedReads.size()+" time: "+time+" Memory (Mbp): "+usedMemory);
		return alignedReads;
	}
	private ReadAlignment alignReadProcess(int pathIdx, String consensus, Map<Long,List<Integer>> reverseKmersSubject,
			int readId, String readName, CharSequence sequence, boolean reverse, int startConsensus, int endConsensus) {
		int debugReadIdx = -1;
		//MinimizersTableReadAlignmentAlgorithm aligner = factory.requestLongReadsAligner(MinimizersTableReadAlignmentAlgorithm.ALIGNMENT_ALGORITHM_DYNAMIC_KMERS);
		LongReadsUngappedSearchHitsClusterAligner aligner = new LongReadsUngappedSearchHitsClusterAligner(LongReadsUngappedSearchHitsClusterAligner.ALIGNMENT_ALGORITHM_DYNAMIC_KMERS);
		//if(readId == 61) System.out.println("Query: "+sequence+"\nsubject: "+consensus.substring(startConsensus, endConsensus));
		ReadAlignment aln = alignRead(aligner,pathIdx, consensus, sequence, reverseKmersSubject);
		if(aln!=null) {
			aln.setReadName(readName);
			aln.setReadNumber(readId);
			aln.setNegativeStrand(reverse);
			aln.setReadCharacters(sequence);
			//aln.setReadCharacters(null);
			if(readId == debugReadIdx) System.out.println("Read name: "+readName+"First alignment attempt: "+aln+" mismatches: "+aln.getNumMismatches());
			return aln;
		}
		if(!haploid) {
			int n = sequence.length()/2;
			CharSequence subqueryLeft = sequence.subSequence(0, n);
			CharSequence subqueryRight = sequence.subSequence(n,sequence.length());
			ReadAlignment alnLeft = alignRead(aligner, pathIdx, subqueryLeft, readName, reverseKmersSubject);
			if(readId==debugReadIdx) System.out.println("Read name: "+readName+" Subsequence length: "+subqueryLeft.length()+" Left aln: "+alnLeft);
			ReadAlignment alnRight = alignRead(aligner, pathIdx, subqueryRight, readName, reverseKmersSubject);
			if(readId==debugReadIdx) System.out.println("Read name: "+readName+" Subsequence length: "+subqueryRight.length()+" Right aln: "+alnRight);
			ReadAlignment selected = alnLeft;
			if(selected == null || (alnRight!=null && alnRight.length()>alnLeft.length())) {
				selected = alnLeft;
			}
			if(selected!=null && selected == alnLeft) {
				selected.setReadName(readName);
				selected.setReadNumber(readId);
				selected.setNegativeStrand(reverse);
				selected.setReadCharacters(sequence);
				//TODO: Do this better
				selected.setCigarString(selected.getCigarString()+(sequence.length()-n)+"S");
				return selected;
			} else if (selected!=null) {
				selected.setReadName(readName);
				selected.setReadNumber(readId);
				selected.setNegativeStrand(reverse);
				selected.setReadCharacters(sequence);
				//TODO: Do this better
				selected.setCigarString(""+n+"S"+selected.getCigarString());
				return selected;
			}
		}
		ReadAlignment aln2 = alignRead(aligner,pathIdx, consensus, sequence, reverseKmersSubject);
		if(aln2!=null && aln2.getAlignmentQuality()>70) {
			System.err.println("WARN: Alignment found for previously unaligned read "+readId+" "+readName+" reverse: "+reverse+". Given limits: "+startConsensus+" "+endConsensus+" aln: "+aln2);
			aln2.setReadName(readName);
			aln2.setReadNumber(readId);
			aln2.setNegativeStrand(reverse);
			aln2.setReadCharacters(sequence);
			return aln2;
		}
		if(buildUnalignedReadRecords && aln==null) {
			ReadAlignment unalignedReadRecord = buildUnalignedReadRecord(readId,readName,sequence);
			return unalignedReadRecord;
		}
		return aln;
	}
	private ReadAlignment buildUnalignedReadRecord(int readId, String readName, CharSequence sequence) {
		ReadAlignment aln = new ReadAlignment(0,0,0,sequence.length(),ReadAlignment.FLAG_READ_UNMAPPED);
		aln.setReadCharacters(sequence);
		return aln;
	}
	private ReadAlignment alignRead(LongReadsUngappedSearchHitsClusterAligner aligner, int subjectIdx, CharSequence subject, CharSequence read, Map<Long,List<Integer>> reverseKmersSubject) {
		String readStr = read.toString();
		
		Map<Integer, Long> codesQuery = codesSampler.computeSequenceCodesAsMap(readStr, 0, read.length());
		if(read.length()==-1) System.out.println("Number of codes query: "+codesQuery.size());
		UngappedSearchHitsCluster bestCluster = MinimizersUngappedSearchHitsClustersFinder.findBestKmersCluster(subject.length(), read.length(), reverseKmersSubject, codesQuery, ShortKmerCodesSampler.DEF_KMER_LENGTH);
		if(bestCluster==null) return null;
		ReadAlignment aln;
		//synchronized (aligner) {
		aln = aligner.buildAlignment(readStr, subject, bestCluster);
		//}
		if(read.length()==-1) System.out.println("Best cluster kmers: "+bestCluster.getCountKmerHitsCluster()+" alignment "+aln);
		if(!evaluateAlignment(aln)) aln = null;
		return aln;
	}
	private boolean evaluateAlignment(ReadAlignment aln) {
		if(aln==null) return false;
		Map<Integer,GenomicVariant> indelCalls = aln.getIndelCalls();
		if(!haploid) return true;
		if(indelCalls==null) return true;
		for(GenomicVariant indelCall:indelCalls.values()) {
			if(indelCall.length()>100) return false;
		}
		return true;
	}
	private List<ReadAlignment> alignInternalPaths(AssemblyGraph graph, AssemblyPath path, int numThreads) {
		int debugIdx = -1;
		int pathIdx = path.getPathId();
		List<AssemblyPath> internalPaths = path.getAlternativeSmallPaths();
		if(internalPaths.size()==0 ) return new ArrayList<>();
		log.info("Aligning internal paths for path: "+path.getPathId()+" number of paths: "+internalPaths.size());
		ReferenceGenome genome = new ReferenceGenome(new QualifiedSequence("", path.getConsensus()));
		//TODO: Select correct platform
		ReadsAligner aligner = new ReadsAligner(genome, Platform.PACBIO);
		aligner.setLog(log);
		aligner.setNumThreads(numThreads);
		aligner.initialize();
		//log.info("Aligning internal paths for path: "+path.getPathId()+" loaded kmer codes table");
		List<ReadAlignment> alignedReads = new ArrayList<ReadAlignment>();
		int totalReads = 0;
		for(AssemblyPath internalPath: internalPaths) {
			List<AssemblyEdge> edges = internalPath.getEdges();
			int n = edges.size();
			for(int j = 0; j < n; j++) {
				AssemblyEdge edge = edges.get(j);
				if(!edge.isSameSequenceEdge()) continue;
				totalReads++;
				QualifiedSequence read = edge.getVertex1().getRead();
				List<ReadAlignment> alns = aligner.alignRead(read);
				if(pathIdx == debugIdx) System.err.println("Aligning internal paths for path: "+path.getPathId()+" Next read: "+read.getName()+" Alignments: "+alns);
				if(alns.size()==0) continue;
				ReadAlignment aln = alns.get(0);
				aln.setReadNumber(edge.getVertex1().getSequenceIndex());
				alignedReads.add(aln);
				List<AssemblyEmbedded> embeddedList = graph.getAllEmbedded(edge.getVertex1().getSequenceIndex());
				for(AssemblyEmbedded embedded:embeddedList) {
					QualifiedSequence embeddedRead = embedded.getRead();
					totalReads++;
					List<ReadAlignment> alnsE = aligner.alignRead(embeddedRead);
					if(alnsE.size()==0) continue;
					aln = alnsE.get(0);
					aln.setReadNumber(embedded.getSequenceId());
					alignedReads.add(aln);
				}
			}
		}
		log.info("Aligning internal paths for path: "+path.getPathId()+" Total reads internal paths: "+totalReads+" aligned: "+alignedReads.size());
		return alignedReads;
	}
}
