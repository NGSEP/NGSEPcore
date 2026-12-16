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
package ngsep.alignments;

import ngsep.sequences.UngappedSearchHit;

import java.util.Collections;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * 
 * @author Jorge Duitama
 * @author Nicolas Rozo Fajardo
 */

public class UngappedSearchHitsClusterBuilder {

	private int clusteringAlgorithm = CLUSTERING_ALGORITHM_KRUSKAL_LIKE;
	public static final int CLUSTERING_ALGORITHM_KRUSKAL_LIKE = 0;
	public static final int CLUSTERING_ALGORITHM_KMEANS_LIKE = 1;
	private int queryLengthDebug = -1;
	private int idxSubjectDebug = -1;
	
	public int getClusteringAlgorithm() {
		return clusteringAlgorithm;
	}

	public void setClusteringAlgorithm(int clusteringAlgorithm) {
		this.clusteringAlgorithm = clusteringAlgorithm;
	}

	public List<UngappedSearchHitsCluster> clusterRegionKmerAlns(int queryLength, int subjectIdx, int subjectLength, List<UngappedSearchHit> sequenceHits) {
		boolean debug = subjectIdx==idxSubjectDebug && queryLength == queryLengthDebug;
		double minHits = Math.min(20,0.01*queryLength);
		if(debug) System.err.println("ClustersBuilder. minHits:" + minHits+" subjectIdx: "+subjectIdx+" raw hits: "+sequenceHits.size()+" start subject: "+sequenceHits.get(0).getSubjectStart());
		if(sequenceHits.size()<minHits) return new ArrayList<>();
		UngappedSearchHitClusteringAlgorithm alg;
		if(clusteringAlgorithm == CLUSTERING_ALGORITHM_KRUSKAL_LIKE) {
			alg = new UngappedSearchHitClusteringAlgorithmKruskal();
			//((UngappedSearchHitClusteringAlgorithmKruskal)alg).setDebug(debug);
		}
		else alg = new UngappedSearchHitClusteringAlgorithmKmeansLike();
		if(debug) System.err.println("ClustersBuilder. Before clustering");
		List<List<UngappedSearchHit>> hitsClusters = alg.clusterLocalSearchHits(sequenceHits);
		if(debug) System.err.println("ClustersBuilder. After clustering");
		//Select hits and within clusters and build objects
		Collections.sort(hitsClusters,(l1,l2)->l2.size()-l1.size());
		if(debug && hitsClusters.size()>0) System.err.println("ClustersBuilder. Current clusters before selecting hits:" + hitsClusters.size()+" Best: "+hitsClusters.get(0).size()+" estimated start: "+hitsClusters.get(0).get(0).estimateSubjectStart()+" limit: "+minHits);
		
		List<UngappedSearchHitsCluster> answer = new ArrayList<>();
		for(List<UngappedSearchHit> hits:hitsClusters) {
			if(debug) System.err.println("ClustersBuilder. Next candidate cluster size: "+hits.size()+" current limit: "+minHits+" est start "+hits.get(0).estimateSubjectStart());
			if(hits.size()<minHits) break;
			List<List<UngappedSearchHit>> subclusters = breakByQueryStart(hits);
			//if(subclusters.size()>1) System.err.println("WARN. Cluster broken in subclusters by query starts. SubjectIdx: "+subjectIdx+" query length: "+queryLength);
			for(List<UngappedSearchHit> subcluster:subclusters) {
				if(subcluster.size()<minHits) continue;
				//List<UngappedSearchHit> selectedHits = collapseAndSelectSortedHits(queryLength, subjectIdx, subjectLength, subcluster);
				UngappedSearchHitsCluster cluster = clusterHitsMaxWeigthPath(queryLength, subjectIdx, subjectLength, subcluster);
				if(debug) System.err.println("ClustersBuilder. Initial hits: "+subcluster.size()+" Selected hits: " + cluster.getCountKmerHitsCluster() + " --- Minimum Hits: " + minHits);
				if(cluster.getCountKmerHitsCluster()<minHits) continue;
				cluster.summarize();
				cluster.setRawKmerHits(sequenceHits.size());
				//TODO: Calculate better or remove
				cluster.setRawKmerHitsSubjectStartSD(1);
				if(debug) System.err.println("ClustersBuilder. Next cluster subject predicted coords: "+cluster.getSubjectPredictedStart()+" "+cluster.getSubjectPredictedEnd()+" subject evidence: "+cluster.getSubjectEvidenceStart()+" "+cluster.getSubjectEvidenceEnd()+" query evidence: "+cluster.getQueryEvidenceStart()+" "+cluster.getQueryEvidenceEnd()+" number of hits: "+cluster.getCountKmerHitsCluster());
				if(cluster.getCountKmerHitsCluster()>=minHits) answer.add(cluster);
				minHits = Math.max(minHits, cluster.getCountKmerHitsCluster()/2);
			}
		}
		if(debug) System.err.println("ClustersBuilder. Final number of clusters: "+answer.size());
		return answer;
	}
	
	/**
	 * Breaks a hits cluster based on large differences in query start. This should not be needed if a good initial clustering algorithm is used
	 * @param hits
	 * @return List<List<UngappedSearchHit>> subclusters
	 */
	private List<List<UngappedSearchHit>> breakByQueryStart(List<UngappedSearchHit> hits) {
		List<List<UngappedSearchHit>> answer = new ArrayList<List<UngappedSearchHit>>();
		Collections.sort(hits, (h1,h2)->h1.getQueryStart()-h2.getQueryStart());
		List<UngappedSearchHit> nextSubcluster = new ArrayList<UngappedSearchHit>();
		int lastQueryStart = 0;
		for(UngappedSearchHit hit:hits) {
			//TODO: define better this parameter
			if(hit.getQueryStart()>lastQueryStart+30000) {
				if(nextSubcluster.size()>0) answer.add(nextSubcluster); 
				nextSubcluster = new ArrayList<UngappedSearchHit>();
			}
			nextSubcluster.add(hit);
			lastQueryStart = hit.getQueryStart();
		}
		if(nextSubcluster.size()>0) answer.add(nextSubcluster);
		return answer;
	}
	
	/**
	 * Method for selecting the hits from which the query alignment process will be carried out. 
	 * The selection of hits is carried out taking into account their entropy and the consistency 
	 * of distances both in the query and the subject
	 * 
	 * @param queryLength Query or read length
	 * @param subjectIdx 
	 * @param subjectLength Lenght of the subject or reference against which the alignment is to 
	 * be carried out
	 * @param hits List with the hits between the kmers of the query and the minimizers of the subject
	 * @return UngappedSearchHitsCluster Cluster object with the hits selected to carry out the process of aligning the query against the subject
	 */
	private UngappedSearchHitsCluster clusterHitsMaxWeigthPath(int queryLength, int subjectIdx, int subjectLength, List<UngappedSearchHit> hits) {
		boolean debug = subjectIdx == idxSubjectDebug && queryLength == queryLengthDebug && hits.size() > 100;
		// Sort hits by query start, from lowest to highest
		Collections.sort(hits, (h1, h2) -> Integer.compare(h1.getQueryStart(), h2.getQueryStart()));

		// Structures for storing the information associated with the heaviest path
		double[] maxWeight = new double[hits.size()];
		int[] predecessor = new int[hits.size()];
		Arrays.fill(maxWeight, 0);
		Arrays.fill(predecessor, -1);

		// The starting point of the algorithm is set to the hit with the smallest query start
		maxWeight[0] = 0;

		// The graph generated from the hits is traversed
		for(int sourceHit = 0; sourceHit < hits.size(); sourceHit++) {
			// Only the hits that have a higher query start than the source are traversed 
			// The information of the minimum sum of distances achieved by each query start is maintained
			UngappedSearchHit h1 = hits.get(sourceHit);
			if (debug) System.out.println("ClustersBuilder. Current node: " + sourceHit + " starts: " + h1.getQueryStart() + " " + h1.getSubjectStart() + " weight: " + maxWeight[sourceHit] + " pred: " + predecessor[sourceHit] + " kmer weight " + h1.getWeight());
			double minimumSum = Double.POSITIVE_INFINITY;
			for(int destinationHit = sourceHit + 1; destinationHit < hits.size(); destinationHit++) {
				
				UngappedSearchHit h2 = hits.get(destinationHit);
				if(!checkIfExistEdge(h1, h2)) continue;
				int currentSum = calculateDistancesSum(h1, h2);
				// If the sum of distances is 100 times greater than or equal to the minimum sum of distances 
				// stored, the process is stopped and the source is updated
				if(currentSum < minimumSum) minimumSum = currentSum;
				else if(currentSum >= 10 * minimumSum) break;
				// An edge only exists between hits if the destination is strictly to the right of the source 
				// in the query
				// The maximum weight is relaxed taking into account the calculated score
				double newWeight = maxWeight[sourceHit] + calculateScore(hits.get(sourceHit), hits.get(destinationHit));
				if(newWeight > maxWeight[destinationHit]){
					maxWeight[destinationHit] = newWeight;
					predecessor[destinationHit] = sourceHit;
				}
			}
		}

		// Search for the hit at which the calculated heaviest path ends
		// Both the weight and the index associated with the hit are maintained
		double finalMaxWeight = Double.NEGATIVE_INFINITY;
		int finalHitIndex = -1;
		for (int i = 0; i < maxWeight.length; i++) {
    		if (maxWeight[i] > finalMaxWeight) {
        		finalMaxWeight = maxWeight[i];
        		finalHitIndex = i;
    		}
		}

		// Structures for storing the heaviest path information
		List<UngappedSearchHit> path = new ArrayList<>();
    	int actualHitIndex = finalHitIndex;

		// Reconstruction of the heaviest path using backtracking
    	while (actualHitIndex != -1) {
        	path.add(hits.get(actualHitIndex));
			// If the score is less than 0.1 the hit is not significant and the 
			// reconstruction is stopped early
        	if(maxWeight[actualHitIndex]<0.1) break;
        	actualHitIndex = predecessor[actualHitIndex];
    	}
    	Collections.reverse(path);

		// The list with the selected hits is returned in the correct order
    	return new UngappedSearchHitsCluster(queryLength, subjectIdx, subjectLength, path);
	}

	/**
	 * 
	 * 
	 * @param sourceHit
	 * @param destinationHit
	 * @return
	 */
	private boolean checkIfExistEdge(UngappedSearchHit sourceHit, UngappedSearchHit destinationHit) {
		return (destinationHit.getQueryStart() - sourceHit.getQueryStart()) > 0 && destinationHit.getSubjectStart() - sourceHit.getSubjectStart() > 0;
	}

	/**
	 * Method that calculates the sum of distances (query and subject) between two hits 
	 * 
	 * @param sourceHit Source hit in the graph
	 * @param destinationHit Destination hit in the graph
	 * @return Sum of distances (query and subject) between the hits
	 */
	private int calculateDistancesSum(UngappedSearchHit sourceHit, UngappedSearchHit destinationHit) {
		int queryDistance = destinationHit.getQueryStart() - sourceHit.getQueryStart();		
		int subjectDistance = Math.abs(destinationHit.getSubjectStart() - sourceHit.getSubjectStart());
		return queryDistance + subjectDistance;
	}

	/**
	 * Method that calculates the compatibility score between two hits
	 * 
	 * @param sourceHit Source hit in the graph
	 * @param destinationHit Destination hit in the graph
	 * @return Compatibility score between two hits
	 */
	private double calculateScore(UngappedSearchHit sourceHit, UngappedSearchHit destinationHit) {
		// To avoid very low entropies that can lead to scores close to zero, the maximum between 
		// the entropy and the value 0.51 is calculated
		double sourceHitWeight = Math.max(0.51, sourceHit.getWeight());
		int queryDistance = destinationHit.getQueryStart() - sourceHit.getQueryStart();		
		int subjectDistance = Math.abs(destinationHit.getSubjectStart() - sourceHit.getSubjectStart());
		// Average distance in kpb
		double avgdKbp = (queryDistance + subjectDistance) / 2000;
		// Penalty multiplier factor of distance. At very large distances it reduces the strength 
		// of the penalty
		double w1 = 1.0 / (1.0 + avgdKbp);
		double w2 = sourceHitWeight;
		// Number of bases in which the hit differs between subject and query
		double diff = Math.abs(queryDistance - subjectDistance);
		// Computed score. Takes into account distance and source hit entropy. It also penalizes 
		// the distance 
		return w1 * w2 - 0.02 * diff;
	}
	
	
	public void printMatrix(int[][] scores) {
		for(int i=0;i<scores.length;i++) {
			for(int j=0;j<scores[i].length;j++) {
				if(j>0) System.out.print("\t");
				System.out.print(""+scores[i][j]);
			}
			System.out.println();
		}
		
	}
}
