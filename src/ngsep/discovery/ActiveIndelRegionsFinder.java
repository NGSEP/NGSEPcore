package ngsep.discovery;

import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;

import ngsep.alignments.ReadAlignment;
import ngsep.genome.GenomicRegion;
import ngsep.genome.GenomicRegionImpl;
import ngsep.genome.GenomicRegionSortedCollection;
import ngsep.genome.GenomicRegionSpanComparator;
import ngsep.genome.ReferenceGenome;
import ngsep.variants.GenomicVariant;
import ngsep.variants.GenomicVariantImpl;

public class ActiveIndelRegionsFinder {
	private PriorityQueue<GenomicRegion> rawRegions = new PriorityQueue<GenomicRegion>((r1,r2)->r1.getFirst()-r2.getFirst());
	private GenomicRegionSortedCollection<GenomicRegion> activeRegions = new GenomicRegionSortedCollection<GenomicRegion>();
	private ReferenceGenome genome;
	
	private int minEventSupportActiveRegion = 2;
	private int flankBasepairsIndel = 1;
	
	
	private int lastActiveRegionEnd = 0;
	
	
	
	
	public ActiveIndelRegionsFinder(ReferenceGenome genome) {
		super();
		this.genome = genome;
	}

	public int getMinEventSupportActiveRegion() {
		return minEventSupportActiveRegion;
	}

	public void setMinEventSupportActiveRegion(int minEventSupportActiveRegion) {
		this.minEventSupportActiveRegion = minEventSupportActiveRegion;
	}

	public int getFlankBasepairsIndel() {
		return flankBasepairsIndel;
	}

	public void setFlankBasepairsIndel(int flankBasepairsIndel) {
		this.flankBasepairsIndel = flankBasepairsIndel;
	}

	public void processAlignment(ReadAlignment aln) {
		Map<Integer,GenomicVariant> alnIndelCalls = aln.getIndelCalls();
		if(alnIndelCalls==null) return;
		for(GenomicVariant indelCall:alnIndelCalls.values()) {
			if(indelCall.length()>50) continue;
			if(activeRegions.findSpanningRegions(indelCall).size()>0) continue;
			GenomicRegion mononucleotideReg = aln.checkMononucleotide(indelCall.getFirst());
			if(mononucleotideReg!=null) {
				GenomicVariant str = GenomicVariantImpl.makeSTRVariant(genome, aln.getSequenceName(), mononucleotideReg.getFirst(), mononucleotideReg.getLast());
				if(str!=null) rawRegions.add(str);
			}
			else if(indelCall.getLast()-indelCall.getFirst()>1) rawRegions.add(new GenomicRegionImpl(aln.getSequenceName(), indelCall.getFirst(), indelCall.getLast()));
			else rawRegions.add(new GenomicRegionImpl(aln.getSequenceName(), indelCall.getFirst()-flankBasepairsIndel, indelCall.getLast()+flankBasepairsIndel));
		}
		updateActiveRegions(aln.getFirst());
	}
	private int countSupport = 0;
	private GenomicRegion nextRegionCandidate;
	private int lastPositionUpdate = 0;
	private void updateActiveRegions(int currentPos) {
		if(currentPos<=lastPositionUpdate) return;
		GenomicRegion rawRegion = rawRegions.peek();
		//System.out.println("Updating active regions until: "+currentPos+" . Raw regions: "+rawRegions.size());
		while(rawRegion != null && rawRegion.getFirst()<currentPos) {
			rawRegions.remove();
			//System.out.println("Updating active regions until: "+currentPos+" candidate: "+nextRegionCandidate+". Next region: "+rawRegion.getFirst()+"-"+rawRegion.getLast()+" support: "+countSupport);
			if(nextRegionCandidate!=null /*&& !isSTR(nextRegionCandidate)*/ && GenomicRegionSpanComparator.getInstance().span(nextRegionCandidate, rawRegion) ) {
				if(rawRegion.getLast()>nextRegionCandidate.getLast()) {
					if(nextRegionCandidate instanceof GenomicVariantImpl) {
						((GenomicVariantImpl)nextRegionCandidate).setLast(rawRegion.getLast());
						((GenomicVariantImpl)nextRegionCandidate).setLength(nextRegionCandidate.getLast()-nextRegionCandidate.getFirst()+1);
					}
					else if(nextRegionCandidate instanceof GenomicRegionImpl) ((GenomicRegionImpl)nextRegionCandidate).setLast(rawRegion.getLast());
				}	
				countSupport++;
			} else if (nextRegionCandidate==null) {
				nextRegionCandidate = rawRegion;
			} else {
				//System.out.println("Adding region "+nextRegionCandidate.getSequenceName()+":"+nextRegionCandidate.getFirst()+"-"+nextRegionCandidate.getLast()+" "+nextRegionCandidate.length()+" support: "+countSupport);
				addActiveRegion (nextRegionCandidate);		
				nextRegionCandidate = rawRegion;
				countSupport=1;
			}
			rawRegion = rawRegions.peek();
		}
		if(nextRegionCandidate!=null && nextRegionCandidate.getLast()<currentPos) {
			//System.out.println("Adding region "+nextRegionCandidate.getSequenceName()+":"+nextRegionCandidate.getFirst()+"-"+nextRegionCandidate.getLast()+" "+nextRegionCandidate.length()+" support: "+countSupport);
			addActiveRegion(nextRegionCandidate);
			nextRegionCandidate = null;
		}
		lastPositionUpdate = currentPos;
	}
	private boolean isSTR(GenomicRegion r) {
		if(!(r instanceof GenomicVariant)) return false;
		return ((GenomicVariant)r).getType()==GenomicVariant.TYPE_STR;
	}

	public boolean isRegionInProgress() {
		return nextRegionCandidate!=null;
	}

	private void addActiveRegion(GenomicRegion nextRegionCandidate) {
		if(countSupport>=minEventSupportActiveRegion) {
			activeRegions.add(nextRegionCandidate);
			lastActiveRegionEnd = Math.max(lastActiveRegionEnd, nextRegionCandidate.getLast());
		}
	}
	
	public void startPileups() {
		activeRegions.forceSort();
	}

	public void updatePileup(PileupRecord pileup) {
		int posPrint = -1;
		List<GenomicRegion> activePileup = activeRegions.findSpanningRegions(pileup.getSequenceName(),pileup.getPosition()).asList();
		if(pileup.getPosition()==posPrint) System.out.println("Spanning Active regions: "+activePileup.size()+" Total active regions: "+activeRegions.size());
		if(activePileup.size()==0) return;
		GenomicRegion r = activePileup.get(0);
		if(pileup.getPosition()==posPrint) System.out.println("Spanning region selected: "+r.getSequenceName()+":"+r.getFirst()+"-"+r.getLast());
		pileup.setActiveRegion(r);
		if(pileup.getPosition()==posPrint) System.out.println("Spanning region selected: "+r.getSequenceName()+":"+r.getFirst()+"-"+r.getLast()+" pileup ref span: "+pileup.getReferenceSpan());
	}

	public void setInputVariants(List<GenomicVariant> inputVariants) {
		for(GenomicRegion region:inputVariants) {
			if(region.getLast()-region.getFirst()>0) activeRegions.add(region);
		}
	}
}
