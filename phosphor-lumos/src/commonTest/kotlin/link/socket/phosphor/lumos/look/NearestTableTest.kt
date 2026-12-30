package link.socket.phosphor.lumos.look

import kotlin.test.Test
import kotlin.test.assertEquals
import kotlin.test.assertTrue
import link.socket.phosphor.lumos.FormSample
import link.socket.phosphor.lumos.Forms
import link.socket.phosphor.lumos.Look
import link.socket.phosphor.lumos.LumosLook
import link.socket.phosphor.math.Vector3

/**
 * PHO-92: the grid search lists exactly what the all-pairs pass did, for a
 * fraction of the work.
 */
class NearestTableTest {
    @Test
    fun `the full lattice matches the all-pairs pass`() {
        val positions = Forms.Lattice(10).sample(0, LumosLook.BASE, 0f).positions
        assertEquals(4_801, positions.size)
        // Every cell is 23 million checks again; a stride reaches the core and the edge alike.
        assertMatchesAllPairs(positions, ReasoningWalk.REACH, stride = 23)
    }

    @Test
    fun `lattices and surface forms match the all-pairs pass at every cell`() {
        for (resolution in 0..5) {
            val lattice = Forms.Lattice(resolution).sample(0, LumosLook.BASE, 0f)
            assertMatchesAllPairs(lattice.positions, ReasoningWalk.REACH)
        }
        for (form in listOf(Forms.Fibonacci, Forms.Cube)) {
            val sample = form.sample(600, LumosLook.BASE, 0f)
            for (reach in listOf(1, 7, ReasoningWalk.REACH)) assertMatchesAllPairs(sample.positions, reach)
        }
    }

    @Test
    fun `uneven and degenerate layouts match the all-pairs pass`() {
        val scattered =
            List(400) { Vector3(Looks.hash(it * 3f + 1f), Looks.hash(it * 3f + 2f), Looks.hash(it * 3f + 3f)) }
        val layouts =
            mapOf(
                "empty" to emptyList(),
                "scattered" to scattered,
                "clump with an outlier" to scattered.map { it * 0.01f } + Vector3(50f, 0f, 0f),
                "far from the origin" to scattered.map { it + Vector3(100f, -200f, 300f) },
                "one spot" to List(40) { Vector3(0.3f, 0.3f, 0.3f) },
                "a line" to List(200) { Vector3(0f, it * 0.01f, 0f) },
                "a plane" to List(225) { Vector3((it % 15) * 0.1f, 0f, (it / 15) * 0.1f) },
            )
        for ((name, positions) in layouts) assertMatchesAllPairs(positions, ReasoningWalk.REACH, name = name)
    }

    @Test
    fun `the full lattice builds in a small fraction of the all-pairs reads`() {
        val positions = Forms.Lattice(10).sample(0, LumosLook.BASE, 0f).positions
        val counted = CountingList(positions)

        NearestTable(counted, ReasoningWalk.REACH)

        val allPairs = positions.size.toLong() * positions.size
        assertTrue(counted.reads < allPairs / 10, "${counted.reads} reads against $allPairs for all pairs")
    }

    @Test
    fun `a second reasoning walk over one sample reuses its table`() {
        val counted = CountingList(Forms.Lattice(6).sample(0, LumosLook.BASE, 0f).positions)
        val sample = FormSample.derive(counted)
        val look = Look(LumosLook.REASONING)

        Looks.forLook(look, sample)
        val first = counted.reads
        Looks.forLook(look, sample)
        val second = counted.reads - first

        // The walk itself reads each cell once, to find where it starts.
        assertEquals(sample.count.toLong(), second)
    }

    private fun assertMatchesAllPairs(
        positions: List<Vector3>,
        reach: Int,
        stride: Int = 1,
        name: String = "${positions.size} cells",
    ) {
        val table = NearestTable(positions, reach)
        for (i in positions.indices step stride) {
            val actual = List(reach) { table.neighbour(i, it) }
            assertEquals(allPairs(positions, i, reach), actual, "$name at reach $reach, neighbours of $i")
        }
    }

    private fun allPairs(
        positions: List<Vector3>,
        index: Int,
        reach: Int,
    ): List<Int> {
        val origin = positions[index]
        val distances =
            DoubleArray(positions.size) {
                val dx = positions[it].x - origin.x
                val dy = positions[it].y - origin.y
                val dz = positions[it].z - origin.z
                (dx * dx + dy * dy + dz * dz).toDouble()
            }
        val nearest =
            positions.indices
                .filter { it != index }
                .sortedWith(compareBy({ distances[it] }, { it }))
                .take(reach)
        return nearest + List(reach - nearest.size) { -1 }
    }

    /** Counts element reads, so the search's cost is asserted without a clock. */
    private class CountingList(private val inner: List<Vector3>) : AbstractList<Vector3>() {
        var reads = 0L
            private set

        override val size: Int get() = inner.size

        override fun get(index: Int): Vector3 {
            reads++
            return inner[index]
        }
    }
}
