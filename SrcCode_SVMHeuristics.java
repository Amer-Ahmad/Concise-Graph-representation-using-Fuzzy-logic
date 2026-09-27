import java.io.*;
import java.util.*;

public class SrcCode_SVMHeuristics {

    private static int numNodes;
    private static int kDimensions = 2;

    private static final List<int[]> edgeList = new ArrayList<>();
    private static final Set<Long> edgeLookupSet = new HashSet<>();
    private static final Map<Integer, Set<Integer>> adjacencyMap = new HashMap<>();

    private static double[][] coordinates;
    private static double[] r;
    private static double[] R;
    private static double[] inRegionDegree;
    private static double globalGraphDensity = 0.0;

    // Continuous Meta-Heuristic RBF Kernel SVM Engine Fields
    private static final List<SamplePair> supportVectors = new ArrayList<>();
    private static double[] svAlpha;
    private static double svmBias = 0.0;

    // Hyperparameters
    private static final int FEATURE_COUNT = 6;
    private static final double RBF_GAMMA = 5.5;
    private static final double REGULARIZATION_C = 50.0;
    private static final int MAX_TRAINING_SAMPLES = 12000;
    private static final int TRAINING_EPOCHS = 25;

    public static void main(String[] args) {
        int[] testDimensions = {2, 7, 12, 17, 33, 42, 54};

        System.out.println(
                "k\tDefinitiveAnswers\tFuzzyAccuracy\tOverallAccuracy"
        );

        for (int k : testDimensions) {
            runExperimentForK(k);
        }
    }

    private static void runExperimentForK(int k) {
        kDimensions = k;
        long startTime = System.currentTimeMillis();

        loadRepositoryDataset("socfb-Colgate88.txt", k);
        computeFastMapEmbeddings(k);
        computeAdaptiveThresholdsFromRealCoordinates();
        trainKernelSVM();

        long totalPairs = 0;
        long overallCorrect = 0;

        // Prediction sweep across all structural combinations
        for (int u = 0; u < numNodes; u++) {
            for (int v = u + 1; v < numNodes; v++) {

                totalPairs++;

                long pairKey =
                        ((long) Math.min(u, v) << 32)
                                | Math.max(u, v);

                int groundTruth =
                        edgeLookupSet.contains(pairKey) ? 1 : 0;

                double d =
                        computeEuclideanDistance(
                                coordinates[u],
                                coordinates[v]
                        );

                // Unified SVM prediction
                int prediction = evaluateKernelSvm(u, v, d);

                if (prediction == groundTruth) {
                    overallCorrect++;
                }
            }
        }

        double pctDefinitive = 0.0;

        double overallAccuracy =
                totalPairs == 0
                        ? 0.0
                        : ((double) overallCorrect / totalPairs) * 100.0;

        double fuzzyAccuracy = overallAccuracy;

        long duration =
                System.currentTimeMillis() - startTime;

        System.out.printf(
                "%d\t%.5f\t\t%.5f\t\t%.5f\t(Duration: %d ms)%n",
                k,
                pctDefinitive,
                fuzzyAccuracy,
                overallAccuracy,
                duration
        );
    }

    /**
     * Computes FastMap embeddings from the graph topology.
     *
     * Non-edge pairs are initially assigned a squared distance of 4.0,
     * while directly connected nodes receive a squared distance of 1.0.
     */
    private static void computeFastMapEmbeddings(int targetK) {

        coordinates = new double[numNodes][targetK];

        double[][] currentDistSq =
                new double[numNodes][numNodes];

        for (int i = 0; i < numNodes; i++) {
            for (int j = 0; j < numNodes; j++) {

                if (i == j) {
                    currentDistSq[i][j] = 0.0;

                } else if (
                        adjacencyMap.containsKey(i)
                                && adjacencyMap.get(i).contains(j)
                ) {
                    currentDistSq[i][j] = 1.0;

                } else {
                    currentDistSq[i][j] = 4.0;
                }
            }
        }

        Random rand = new Random(42);

        for (int dim = 0; dim < targetK; dim++) {

            int p1 = rand.nextInt(numNodes);

            int p2 =
                    findFarthestObject(
                            p1,
                            currentDistSq
                    );

            p1 =
                    findFarthestObject(
                            p2,
                            currentDistSq
                    );

            double d12Sq =
                    currentDistSq[p1][p2];

            if (d12Sq == 0.0) {
                break;
            }

            // Project all objects onto the current FastMap axis
            for (int i = 0; i < numNodes; i++) {

                double di1Sq =
                        currentDistSq[i][p1];

                double di2Sq =
                        currentDistSq[i][p2];

                double xi =
                        (di1Sq + d12Sq - di2Sq)
                                / (2.0 * Math.sqrt(d12Sq));

                coordinates[i][dim] =
                        Double.isNaN(xi) || Double.isInfinite(xi)
                                ? 0.0
                                : xi;
            }

            // Remove the contribution of the current dimension
            for (int i = 0; i < numNodes; i++) {
                for (int j = 0; j < numNodes; j++) {

                    double diff =
                            coordinates[i][dim]
                                    - coordinates[j][dim];

                    currentDistSq[i][j] =
                            Math.max(
                                    0.0,
                                    currentDistSq[i][j]
                                            - (diff * diff)
                            );
                }
            }
        }
    }

    private static int findFarthestObject(
            int obj,
            double[][] distSqMatrix
    ) {
        int farthest = obj;
        double maxDist = -1.0;

        for (int i = 0; i < numNodes; i++) {

            if (distSqMatrix[obj][i] > maxDist) {
                maxDist = distSqMatrix[obj][i];
                farthest = i;
            }
        }

        return farthest;
    }

    /**
     * Computes adaptive lower and upper distance boundaries
     * for each node.
     */
    public static void computeAdaptiveThresholdsFromRealCoordinates() {

        final double BETA = 0.15;

        for (int i = 0; i < numNodes; i++) {

            Set<Integer> neighbors =
                    adjacencyMap.get(i);

            if (neighbors == null || neighbors.isEmpty()) {
                r[i] = 0.01;
                R[i] = 2.5;
                continue;
            }

            double sumDist = 0.0;
            double minDist = Double.MAX_VALUE;

            for (int neighbor : neighbors) {

                double dist =
                        computeEuclideanDistance(
                                coordinates[i],
                                coordinates[neighbor]
                        );

                sumDist += dist;

                if (dist < minDist) {
                    minDist = dist;
                }
            }

            double mean =
                    sumDist / neighbors.size();

            r[i] =
                    Math.max(
                            0.01,
                            minDist * BETA
                    );

            R[i] =
                    mean + (1.25 * (mean - r[i]));

            if (r[i] >= R[i]) {
                R[i] = r[i] + 0.2;
            }
        }
    }

    /**
     * Extracts the six-dimensional feature vector used by the RBF kernel.
     */
    private static double[] extractFeatures(
            int u,
            int v,
            double d
    ) {

        double[] features =
                new double[FEATURE_COUNT];

        // F0: Distance Interval Ratio
        double rangeU = R[u] - r[u];
        double rangeV = R[v] - r[v];

        double estDist1 =
                rangeU > 0.0
                        ? (R[u] - d) / rangeU
                        : 0.5;

        double estDist2 =
                rangeV > 0.0
                        ? (R[v] - d) / rangeV
                        : 0.5;

        features[0] =
                Math.max(
                        0.0,
                        Math.min(
                                1.0,
                                Math.min(estDist1, estDist2)
                        )
                );

        // F1: Structural Regional Density Index
        features[1] =
                Math.max(
                        0.0,
                        Math.min(
                                1.0,
                                (inRegionDegree[u]
                                        + inRegionDegree[v])
                                        / 2.0
                        )
                );

        // F2: Cosine Similarity Vector Alignment
        double cosine =
                computeCosineSimilarity(
                        coordinates[u],
                        coordinates[v]
                );

        features[2] =
                (cosine + 1.0) / 2.0;

        // F3: Topological Jaccard Intersection
        features[3] =
                computeJaccardHeuristic(u, v);

        // F4: Global Graph Density
        features[4] =
                globalGraphDensity;

        // F5: Spatial Angular Profile
        double clampedCosine =
                Math.max(
                        -1.0,
                        Math.min(1.0, cosine)
                );

        features[5] =
                Math.acos(clampedCosine) / Math.PI;

        return features;
    }

    private static double computeJaccardHeuristic(
            int u,
            int v
    ) {

        Set<Integer> neighborsU =
                adjacencyMap.get(u);

        Set<Integer> neighborsV =
                adjacencyMap.get(v);

        if (neighborsU == null
                || neighborsV == null
                || neighborsU.isEmpty()
                || neighborsV.isEmpty()) {

            return 0.0;
        }

        int intersectionSize = 0;

        if (neighborsU.size() < neighborsV.size()) {

            for (int n : neighborsU) {
                if (neighborsV.contains(n)) {
                    intersectionSize++;
                }
            }

        } else {

            for (int n : neighborsV) {
                if (neighborsU.contains(n)) {
                    intersectionSize++;
                }
            }
        }

        int unionSize =
                neighborsU.size()
                        + neighborsV.size()
                        - intersectionSize;

        return unionSize == 0
                ? 0.0
                : (double) intersectionSize / unionSize;
    }

    /**
     * Trains the RBF kernel model using positive edge samples
     * and negative non-edge samples.
     */
    public static void trainKernelSVM() {

        supportVectors.clear();

        List<SamplePair> candidates =
                new ArrayList<>();

        Random rand = new Random(42);

        int target =
                MAX_TRAINING_SAMPLES / 2;

        // Positive samples
        List<int[]> shuffledEdges =
                new ArrayList<>(edgeList);

        Collections.shuffle(
                shuffledEdges,
                rand
        );

        int pos = 0;

        for (int[] edge : shuffledEdges) {

            if (pos >= target) {
                break;
            }

            int u = edge[0];
            int v = edge[1];

            double d =
                    computeEuclideanDistance(
                            coordinates[u],
                            coordinates[v]
                    );

            candidates.add(
                    new SamplePair(
                            extractFeatures(u, v, d),
                            1.0
                    )
            );

            pos++;
        }

        // Negative samples
        int neg = 0;
        int attempts = 0;

        while (
                neg < target
                        && attempts++ < target * 35
        ) {

            int u =
                    rand.nextInt(numNodes);

            int v =
                    rand.nextInt(numNodes);

            if (u == v) {
                continue;
            }

            long pairKey =
                    ((long) Math.min(u, v) << 32)
                            | Math.max(u, v);

            if (edgeLookupSet.contains(pairKey)) {
                continue;
            }

            double d =
                    computeEuclideanDistance(
                            coordinates[u],
                            coordinates[v]
                    );

            candidates.add(
                    new SamplePair(
                            extractFeatures(u, v, d),
                            -1.0
                    )
            );

            neg++;
        }

        if (candidates.isEmpty()) {
            svAlpha = new double[0];
            svmBias = 0.0;
            return;
        }

        supportVectors.addAll(candidates);

        int m =
                supportVectors.size();

        svAlpha =
                new double[m];

        svmBias = 0.0;

        // Kernel training
        for (int epoch = 0;
             epoch < TRAINING_EPOCHS;
             epoch++) {

            for (int i = 0; i < m; i++) {

                double f_i =
                        svmBias;

                for (int j = 0; j < m; j++) {

                    f_i +=
                            svAlpha[j]
                                    * supportVectors
                                    .get(j)
                                    .label
                                    * computeRbfKernel(
                                    supportVectors
                                            .get(j)
                                            .features,
                                    supportVectors
                                            .get(i)
                                            .features
                            );
                }

                SamplePair sample =
                        supportVectors.get(i);

                if (sample.label * f_i < 1.0) {

                    svAlpha[i] +=
                            REGULARIZATION_C
                                    / (epoch + 1.0);

                    svmBias +=
                            0.05 * sample.label;
                }
            }
        }
    }

    private static int evaluateKernelSvm(
            int u,
            int v,
            double d
    ) {

        double[] f =
                extractFeatures(u, v, d);

        double score =
                svmBias;

        for (int i = 0;
             i < supportVectors.size();
             i++) {

            if (svAlpha[i] > 0.0) {

                score +=
                        svAlpha[i]
                                * supportVectors
                                .get(i)
                                .label
                                * computeRbfKernel(
                                supportVectors
                                        .get(i)
                                        .features,
                                f
                        );
            }
        }

        return score >= 0.0
                ? 1
                : 0;
    }

    private static double computeRbfKernel(
            double[] x1,
            double[] x2
    ) {

        double sum = 0.0;

        for (int i = 0;
             i < x1.length;
             i++) {

            double diff =
                    x1[i] - x2[i];

            sum += diff * diff;
        }

        return Math.exp(
                -RBF_GAMMA * sum
        );
    }

    private static double computeEuclideanDistance(
            double[] p1,
            double[] p2
    ) {

        double sum = 0.0;

        for (int i = 0;
             i < p1.length;
             i++) {

            double diff =
                    p1[i] - p2[i];

            sum += diff * diff;
        }

        return Math.sqrt(sum);
    }

    private static double computeCosineSimilarity(
            double[] p1,
            double[] p2
    ) {

        double dot = 0.0;
        double nA = 0.0;
        double nB = 0.0;

        for (int i = 0;
             i < p1.length;
             i++) {

            dot +=
                    p1[i] * p2[i];

            nA +=
                    p1[i] * p1[i];

            nB +=
                    p2[i] * p2[i];
        }

        if (nA == 0.0 || nB == 0.0) {
            return 0.0;
        }

        return dot /
                (Math.sqrt(nA) * Math.sqrt(nB));
    }

    /**
     * Loads the graph from the repository dataset.
     *
     * Expected format:
     *
     * First line:
     *     <numberOfNodes> <numberOfEdges>
     *
     * Following lines:
     *     <u> <v>
     */
    private static void loadRepositoryDataset(
            String filePath,
            int k
    ) {

        edgeList.clear();
        edgeLookupSet.clear();
        adjacencyMap.clear();

        try (
                BufferedReader br =
                        new BufferedReader(
                                new FileReader(filePath)
                        )
        ) {

            String headerLine =
                    br.readLine();

            if (headerLine == null) {
                return;
            }

            String[] tokens =
                    headerLine.trim().split("\\s+");

            if (tokens.length == 0) {
                return;
            }

            numNodes =
                    Integer.parseInt(tokens[0]);

            for (int i = 0;
                 i < numNodes;
                 i++) {

                adjacencyMap.put(
                        i,
                        new HashSet<>()
                );
            }

            String currentLine;

            while (
                    (currentLine = br.readLine())
                            != null
            ) {

                currentLine =
                        currentLine.trim();

                if (currentLine.isEmpty()) {
                    continue;
                }

                String[] edgeTokens =
                        currentLine.split("\\s+");

                if (edgeTokens.length < 2) {
                    continue;
                }

                int u =
                        Integer.parseInt(
                                edgeTokens[0]
                        );

                int v =
                        Integer.parseInt(
                                edgeTokens[1]
                        );

                int maxId =
                        Math.max(u, v);

                if (maxId >= numNodes) {

                    for (
                            int i = numNodes;
                            i <= maxId;
                            i++
                    ) {
                        adjacencyMap.putIfAbsent(
                                i,
                                new HashSet<>()
                        );
                    }

                    numNodes =
                            maxId + 1;
                }

                int minNode =
                        Math.min(u, v);

                int maxNode =
                        Math.max(u, v);

                long pairKey =
                        ((long) minNode << 32)
                                | maxNode;

                if (!edgeLookupSet.contains(pairKey)) {

                    edgeLookupSet.add(
                            pairKey
                    );

                    edgeList.add(
                            new int[]{
                                    minNode,
                                    maxNode
                            }
                    );

                    adjacencyMap
                            .get(minNode)
                            .add(maxNode);

                    adjacencyMap
                            .get(maxNode)
                            .add(minNode);
                }
            }

        } catch (IOException e) {

            System.err.println(
                    "Error reading graph file: "
                            + e.getMessage()
            );

            return;
        }

        r =
                new double[numNodes];

        R =
                new double[numNodes];

        inRegionDegree =
                new double[numNodes];

        for (int i = 0;
             i < numNodes;
             i++) {

            int nodeDegree =
                    adjacencyMap.containsKey(i)
                            ? adjacencyMap
                              .get(i)
                              .size()
                            : 0;

            inRegionDegree[i] =
                    Math.min(
                            0.95,
                            (double) nodeDegree
                                    / (Math.max(
                                    1,
                                    numNodes
                            ) * 0.15)
                    );
        }

        long possiblePairs =
                ((long) numNodes
                        * (numNodes - 1))
                        / 2;

        globalGraphDensity =
                possiblePairs == 0
                        ? 0.0
                        : (double) edgeList.size()
                          / possiblePairs;
    }

    private static class SamplePair {

        double[] features;
        double label;

        SamplePair(
                double[] features,
                double label
        ) {
            this.features = features;
            this.label = label;
        }
    }
}
