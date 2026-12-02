#---Flat bounding volume hierarchies------------------------------------------------------------------
#   A BVH stored as an array of nodes in depth-first order with escape indices, for a stackless
#   traversal (also on GPUs): an internal node is followed by its left subtree and then its right
#   subtree; `skip` is the node to continue with when the subtree is not visited (or after a leaf).
#   The leaves point to ranges of an array of entries (indices of the objects: the daughters of a
#   volume, the components of a MultiUnion or of a boolean shape). Built with `flatten_bvh!`.

struct BVHNode{T<:AbstractFloat}
    aabb::AABB{T}
    first::Int32     # leaf: first entry in the array of entries (0 for internal nodes)
    count::Int32     # leaf: number of entries
    skip::Int32      # next node when the subtree is not visited (0 = end of traversal)
end

"State of a traversal of a flat BVH (see `bvh_next`)."
struct BVHIterator
    node::Int32      # next node to visit (0 = done)
    j::Int32         # next entry of the current leaf
    jend::Int32      # last entry of the current leaf
end
@inline bvh_start(root::Integer) = BVHIterator(Int32(root), Int32(1), Int32(0))

# Next entry (its value in `entries`) of the leaves whose nodes and ancestors pass `nodetest` (on their
# bounding boxes) that passes `entrytest`, or 0 when the traversal is done
@inline function bvh_next(nodes, entries, it::BVHIterator, nodetest::F, entrytest::G) where {F,G}
    node, j, jend = it.node, it.j, it.jend
    while true
        while j <= jend                                   # entries of the current leaf
            v = @inbounds entries[j]
            j += Int32(1)
            entrytest(v) && return v, BVHIterator(node, j, jend)
        end
        node == 0 && return zero(eltype(entries)), BVHIterator(node, j, jend)
        n = @inbounds nodes[node]
        if nodetest(n.aabb)
            if n.count > 0                                # leaf: visit its entries, then escape
                j, jend = n.first, n.first + n.count - Int32(1)
                node = n.skip
            else                                          # internal: descend (left child follows)
                node += Int32(1)
            end
        else
            node = n.skip
        end
    end
end

# Distance from a point to a box (0 inside): a lower bound of the distance to what the box contains
@inline function _box_distance(bb::AABB{T}, p::Point3{T}) where T
    dx = max(bb.min[1] - p[1], zero(T), p[1] - bb.max[1])
    dy = max(bb.min[2] - p[2], zero(T), p[2] - bb.max[2])
    dz = max(bb.min[3] - p[3], zero(T), p[3] - bb.max[3])
    return sqrt(dx * dx + dy * dy + dz * dz)
end
