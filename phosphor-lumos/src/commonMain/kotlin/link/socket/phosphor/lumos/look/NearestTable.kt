package link.socket.phosphor.lumos.look

import kotlin.math.cbrt
import kotlin.math.floor
import kotlin.math.max
import kotlin.math.min
import link.socket.phosphor.math.Vector3

/**
 * Each cell's [reach] nearest other cells, nearest first.
 *
 * Thinking Orbs' `nearest(pts, i, k)`, with a uniform grid as the broad phase:
 * each cell searches outward ring by ring, keeping a short sorted list, and
 * stops once the list is full and closer than anything an unvisited ring could
 * hold. It is built on the frame thread, at the first switch into the reasoning
 * look, so the all-pairs pass this replaces (23 million distance checks at
 * 4,801 cells) was a visible stall. Cells spread evenly cost about
 * `O(N · reach)`; only cells piled onto one spot approach all-pairs again.
 *
 * Ties fall to the lower index, so the table is a pure function of the positions
 * and never of how the search is organised. The running list keeps its
 * distances in doubles: on Kotlin/JS a `FloatArray` is a `Float32Array`, which
 * would round a stored distance away from the one just computed and flip the
 * order of near-equal neighbours. A cell with fewer than [reach] others lists
 * what there is and `-1` after.
 *
 * @property reach Neighbours kept per cell; `> 0`.
 */
internal class NearestTable(
    positions: List<Vector3>,
    val reach: Int,
) {
    init {
        require(reach > 0) { "reach must be > 0, was $reach" }
    }

    /** Cells in the table. */
    val count: Int = positions.size

    private val table = IntArray(count * reach) { -1 }

    init {
        val grid = Grid(positions, reach)
        val bestDistance = DoubleArray(reach)
        val bestIndex = IntArray(reach)
        for (i in 0 until count) {
            val origin = positions[i]
            val cx = grid.cellX(origin)
            val cy = grid.cellY(origin)
            val cz = grid.cellZ(origin)
            var kept = 0
            var ring = 0
            while (ring <= grid.maxRing) {
                for (z in max(cz - ring, 0)..min(cz + ring, grid.nz - 1)) {
                    val zEdge = z == cz - ring || z == cz + ring
                    for (y in max(cy - ring, 0)..min(cy + ring, grid.ny - 1)) {
                        // Only the ring's shell is new: a row through its inside has just the two ends.
                        val wholeRow = zEdge || y == cy - ring || y == cy + ring
                        val stride = if (wholeRow) 1 else 2 * ring
                        for (x in cx - ring..cx + ring step max(stride, 1)) {
                            if (x < 0 || x >= grid.nx) continue
                            val bucket = grid.bucket(x, y, z)
                            for (k in grid.bucketStart[bucket] until grid.bucketStart[bucket + 1]) {
                                val j = grid.items[k]
                                if (j == i) continue
                                val other = positions[j]
                                val dx = other.x - origin.x
                                val dy = other.y - origin.y
                                val dz = other.z - origin.z
                                val distance = (dx * dx + dy * dy + dz * dz).toDouble()
                                if (kept == reach) {
                                    val worst = bestDistance[reach - 1]
                                    if (distance > worst || (distance == worst && j > bestIndex[reach - 1])) continue
                                }
                                // Insert in order; the list is short, so a shift beats a heap.
                                var slot = if (kept < reach) kept else reach - 1
                                while (
                                    slot > 0 &&
                                    (
                                        bestDistance[slot - 1] > distance ||
                                            (bestDistance[slot - 1] == distance && bestIndex[slot - 1] > j)
                                    )
                                ) {
                                    bestDistance[slot] = bestDistance[slot - 1]
                                    bestIndex[slot] = bestIndex[slot - 1]
                                    slot--
                                }
                                bestDistance[slot] = distance
                                bestIndex[slot] = j
                                if (kept < reach) kept++
                            }
                        }
                    }
                }
                // Anything past this ring is at least ring × cellSize away. Strictly closer, since an
                // equal distance out there could still win its tie; the slack covers float rounding.
                val bound = ring * grid.cellSize
                if (kept == reach && bestDistance[reach - 1] < bound * bound * BOUND_SLACK) break
                ring++
            }
            val base = i * reach
            for (slot in 0 until kept) table[base + slot] = bestIndex[slot]
        }
    }

    /** The [slot]th nearest cell to [index], or `-1` past the cells there are. */
    fun neighbour(
        index: Int,
        slot: Int,
    ): Int = table[index * reach + slot]

    /**
     * Buckets over the positions' bounding box, sized from the longest side so
     * the few rings around a cell hold its [reach] nearest whatever the count.
     * Bucket `b` holds `items[bucketStart[b] until bucketStart[b + 1]]`.
     */
    private class Grid(
        positions: List<Vector3>,
        reach: Int,
    ) {
        private val minX: Double
        private val minY: Double
        private val minZ: Double
        val cellSize: Double
        val nx: Int
        val ny: Int
        val nz: Int
        val maxRing: Int
        val bucketStart: IntArray
        val items: IntArray

        init {
            var loX = Double.POSITIVE_INFINITY
            var loY = Double.POSITIVE_INFINITY
            var loZ = Double.POSITIVE_INFINITY
            var hiX = Double.NEGATIVE_INFINITY
            var hiY = Double.NEGATIVE_INFINITY
            var hiZ = Double.NEGATIVE_INFINITY
            for (p in positions) {
                loX = min(loX, p.x.toDouble())
                loY = min(loY, p.y.toDouble())
                loZ = min(loZ, p.z.toDouble())
                hiX = max(hiX, p.x.toDouble())
                hiY = max(hiY, p.y.toDouble())
                hiZ = max(hiZ, p.z.toDouble())
            }
            minX = loX
            minY = loY
            minZ = loZ
            val extent = max(hiX - loX, max(hiY - loY, hiZ - loZ))
            val divisions = cbrt(positions.size * BUCKETS_PER_REACH / reach).coerceAtLeast(1.0)
            // No spread to divide (no cells, one spot, or a position that is not finite): one bucket.
            val divisible = extent > 0.0 && extent.isFinite()
            cellSize = if (divisible) extent / divisions else 1.0
            nx = if (divisible) cellsAcross(hiX - loX) else 1
            ny = if (divisible) cellsAcross(hiY - loY) else 1
            nz = if (divisible) cellsAcross(hiZ - loZ) else 1
            maxRing = max(nx, max(ny, nz)) - 1

            val bucketOf = IntArray(positions.size) { positions[it].let { p -> bucket(cellX(p), cellY(p), cellZ(p)) } }
            bucketStart = IntArray(nx * ny * nz + 1)
            for (b in bucketOf) bucketStart[b + 1]++
            for (b in 1 until bucketStart.size) bucketStart[b] += bucketStart[b - 1]
            val fill = bucketStart.copyOf()
            items = IntArray(positions.size)
            for (j in bucketOf.indices) items[fill[bucketOf[j]]++] = j
        }

        private fun cellsAcross(side: Double): Int = floor(side / cellSize).toInt() + 1

        fun cellX(p: Vector3): Int = cell(p.x - minX, nx)

        fun cellY(p: Vector3): Int = cell(p.y - minY, ny)

        fun cellZ(p: Vector3): Int = cell(p.z - minZ, nz)

        private fun cell(
            offset: Double,
            cells: Int,
        ): Int = if (cells == 1) 0 else (offset / cellSize).toInt().coerceIn(0, cells - 1)

        fun bucket(
            x: Int,
            y: Int,
            z: Int,
        ): Int = (z * ny + y) * nx + x
    }

    private companion object {
        /** Buckets per [reach] cells: about `0.1`, one grid step, for the 4,801-cell lattice at reach 24. */
        const val BUCKETS_PER_REACH: Double = 40.0

        /** Shrinks the squared stopping bound past any rounding in a `Float` squared distance. */
        const val BOUND_SLACK: Double = 1.0 - 1e-5
    }
}
