This page describes the theory and interesting implementation details of these algorithms. As I haven't had time to write any of this up for proper peer review yet, this is as close to a paper as you'll get for now. Before the technical write-up, here is a road map of the features implemented so far and what could come next:

# Road Map

- [x] Write a parallel mesh Boolean algorithm.
- [x] Write a parallel broad phase collider to speed up the Boolean.
- [x] Create a manifold triangulator.
- [x] Verify mesh Boolean's manifoldness guarantee.
- [x] Make triangulator geometrically robust to degeneracies.
- [x] Flesh out Manifold's API.
- [x] Change symbolic perturbation to improve behavior for coplanar faces.
- [x] Add extrusion constructors for Manifold.
- [x] Build interesting samples.
- [x] Upgrade to CUDA 11, Ubuntu 20.04, Assimp 5.0.
- [x] Import/Export 3MF & glTF.
- [x] Add mesh decimation to remove degenerate triangles. 
- [x] Do a perf pass to look into simple optimizations.
- [x] Enable smooth interpolation of triangle meshes.
- [x] Add support for textures and other mesh properties.
- [ ] Add slicing function to output Polygons from Manifolds.
- [ ] Build a voxel system with Marching Cubes to generate complex Manifolds.
- [ ] Build a straight skeleton library for Polygon offsets and building roofs.
- [ ] Build a sweep-plane algorithm to remove self-overlaps from Manifolds.
- [ ] Demonstrate a VSCode extension to render the output for an OpenSCAD-like interface.
- [ ] Expand the Polygon API to mirror the Manifold API.
- [ ] Integrate code coverage results to the CI.
- [ ] Add Python bindings.
- [ ] Build an OpenSCAD cross compiler to import objects and libraries.

# Manifoldness

What does it mean to be manifold and why should you care? Here we are dealing with triangle meshes, which are a simple form of B-rep, or boundary representation, which is to say a solid that is represented implicitly by defining only its boundary, or surface. The trouble is, this implicit definition of solidity is only valid if the boundary is manifold, meaning has no gaps, holes or edges. Think of a Mobius strip: it is a surface, but it does not represent the boundary of any solid.

This property is not important in 3D rendering, and is thus largely ignored in the animation world, and often even in the CAD world. It *is* important in engineering and manufacturing, because a non-manifold mesh does not define a solid and so any processing related to analyzing or building that object will either fail or become unreliable. Thus a large amount of middle-ware, both automated and manual, exists for fixing CAD models so they can be used downstream. Closing the design loop with powerful analysis tools like FEA and CFD in an automated optimization could vastly improve the efficiency of design, especially in conjunction with additive manufacturing's ability to easily build complex geometry. However, the lack of reliability of the computational geometry foundations, combined with the manual nature of CAD, means this level of round-trip automation is not currently feasible. 

The goal of this library is to create a robust computational geometry foundation from which advanced use cases like the above can be realized. 

## Manifoldness definition

There are many definitions of manifoldness, most of them from the realm of mathematics. Common definitions will tell you things like the set of manifold objects is not closed under Boolean operations (joining solids) because if you join two cubes along an edge, that edge will join to four surfaces instead of two, so it is no longer manifold. This is not a terribly useful definition in the realm of computational geometry.

Instead, we choose here to separate the concepts of geometry and topology. We will define geometry as anything involving position in space. These will generally be represented in floating-point and mostly refers to vertex properties like positions, normals, etc (see [Overlaps](#overlaps)). Topology on the other hand, will be anything related to connection. These will generally be represented as integers and applies to faces and edges, which refer to each other and vertices by index.

The key thing to remember is that topology is exact, while geometry is inexact due to floating-point rounding. For this reason, we will choose a definition of manifoldness which relies solely on topology, so as to get consistent results.

As such we will use the same definition of manifoldness as is used in the 3D Manufacturing Format spec: [3MF Core Spec](https://github.com/3MFConsortium/spec_core/blob/master/3MF%20Core%20Specification.md), section 4.1 (disclosure: I wrote most of the 3MF core spec while I was a member of their working group). Paraphrased:

>Every edge of every triangle must contain the same two vertices (by index) as exactly one other triangle edge, and the start and end vertices must switch places between these two edges. The triangle vertices must appear in counter-clockwise order when viewed from the outside of the manifold.

This definition has the convenient property that the set of manifold meshes IS closed under Boolean operations, since duplicate vertices are allowed as that is a geometric property.

# Mesh Boolean

A mesh Boolean operation is the 3D equivalent of the logical Boolean operation, where every point in space is either true (inside the object) or false (outside). The result of a Boolean operation between two solids is another solid, where a Boolean OR is the union of the solids, AND NOT is the difference, while AND is the intersection. 

The method used here to create a numerically stable, guaranteed manifold result comes from [Julian Smith](https://github.com/elalish/manifold/blob/master/docs/RobustBoolean.pdf), whose dissertation includes not only several very powerful computational geometry algorithms, but also a very clear description of the numerical difficulties associated with computational geometry generally. I highly encourage reading it in its entirety if you want a solid grounding in this field. A very brief synopsis is that Euclidean geometry is based on real numbers, and does not hold in a finite-precision computer. Most existing methods either assume "general position" (none of the inputs are close to coincident or coplanar, which is rarely true in practice) or they use exact or arbitrary precision arithmetic, which is slow, complex, and often still suffers failures in edge cases. 

Smith's approach was to instead accept the error inherent both in floating-point arithmetic and in float-point representations (after all, even the inputs are rounded so treating them as exact is somewhat meaningless) and focus instead on creating a result that is manifold by construction. One of the best things about his solution is that it does not rely on any kind of exact arithmetic kernel, but instead ensures that each geometric computation is based on those before it, in such a way that the same question is never asked in two different ways. This is key because while Euclidean geometry might say that one result will imply another, with floating-point error that is often no longer true, resulting in conflicting answers that derail an algorithm.

## Novel contributions

My contributions, besides building this as an open source library, include parallelizing his algorithm and adding a [parallel broad phase collider](https://github.com/elalish/manifold/blob/master/docs/karras2012hpg_paper.pdf) to get it down from O(*n*<sup>2</sup>) to O(*n*log*n*) - more detail below. I also changed his symbolic perturbation to give more useful and intuitive results. The Boolean does not account for any tolerance, so symbolic perturbation is used to break ties for geometry that is exactly floating-point equal in any of the three axes. For axis-aligned, coincident faces (which are very common), it is convenient to avoid creating infinitely-thin shards and holes. This version perturbs the first mesh in the surface normal direction for a Union operation and the opposite for a Difference or Intersection operation, thus ensuring that e.g. touching cubes are merged, equal-height differences produce through-holes, and a mesh minus itself produces an empty mesh.

A couple of key points glossed over in Smith's dissertation were the difficulties of [triangulation](#polygon-triangulation) and [degenerate removal](#degenerate-removal), which I have now overcome after much effort. My other contributions are in developing what I hope is a clear and pleasant API to use, including the ability to keep track of arbitrary [properties](#vertex-properties) on these manifolds as they undergo operations so that things like textures can be naturally supported without putting any restrictions on which properties or how they should be handled. I also created a way to [smoothly refine](#smooth-mesh-interpolation) a manifold, allowing simple triangle meshes to approach the arbitrary precision of [NURBS](https://en.wikipedia.org/wiki/Non-uniform_rational_B-spline), which are the basis of most CAD software.

## Performance

It's difficult to apply the big-O notion of performance to the mesh Boolean operation because of its very nature. Even if we assume that both input meshes have O(*n*) triangles, the resulting number of intersections (new vertices/triangles) could be anywhere from zero to O(*n*<sup>2</sup>) for sufficiently contrived geometry. However, to make the analysis somewhat meaningful for realistic cases, it is convenient to consider spheres, where the input's O(*n*) refers to partitioning the surface into *n* triangles of roughly equal edge lengths. If the two input spheres have a non-trivial overlap, then it is easy to see that there will be O(*n*<sup>1/2</sup>) intersections, since *n* refers to a two-dimensional surface, while the intersections refer to a one-dimensional curve. 

Smith's algorithm would still be O(*n*<sup>2</sup>), since each triangle of the first mesh would need to be checked for intersection with each triangle from the second mesh. By using a Bounding Volume Hierarchy (BVH) broad phase, this is reduced to O(*n*log*n*) work, and better yet it is parallelized across a GPU. The rest of the computation ideally involves just the intersections, and so is only O(*n*<sup>1/2</sup>), though in practice this often takes longer than the broad phase. Largely this is because the triangulation and degenerate removal steps have not been parallelized. 

This code base makes extensive use of NVidia's Thrust library, which is convenient for the vector-based parallelization used here and also allows the code to be compiled for either CPU or GPU. This is especially important since many computers don't have an NVidia GPU, for instance the free CI built into GitHub Actions. However, optimizing code for GPU parallelization also helps performance on CPU-based machines, as these practices aid in efficient cache usage and in pipelining operations. Now that C++20 parallel algorithms are available, it's on the [road map](#road-map) to switch, since that's what the Thrust library led to anyway and it will simplify and probably speed up the code. 

# Overlaps

While manifoldness is the exact, topological part of our system, this is a geometry library and the geometric aspects are the important and tricky parts to solve. The whole point of building a mesh Boolean algorithm is to take care of geometric overlaps in a manifold way. If that is not necessary for your application, you can simply use something like CSG (Constructive Solid Geometry), which tends to just take care of rendering the result correctly, rather than actually calculating all of the intersections.

Given that the whole point of the mesh Boolean is to remove overlaps, why not make that part of the guarantee? The reason is better described by [Julian Smith](https://github.com/elalish/manifold/blob/master/docs/RobustBoolean.pdf), but to paraphrase: it's hard. Limited machine precision means it is nearly impossible to get consistent geometric results. This is a problem not just for a Boolean algorithm, but even for simple linear operations like rotation. If we loosely define a marginal mesh as one which is close to self-overlapping, but not quite (by some arbitrary metric), then the rounding involved with rotating it by some angle can easily make it cross over to actually self-overlapping. 

Smith's algorithm is actually capable of handling self-overlapping input, but this creates self-overlapping polygons in the output, and triangulating these is so arbitrary that it often turns small overlaps into huge overlaps. Therefore, this 3D Boolean instead only guarantees a solution in the case of non-overlapping input. However, given the output of one operation should be valid input to the next, and given the above difficulties with marginal input, we need a different definition of valid input.

## Definition of &epsilon;-valid

> We define non-overlapping geometry in the usual fashion: taking the inputs as exact, every point in space that is not on the boundary has a winding number of either 0 or 1 (outside or inside, respectively). An &epsilon;-valid input is one for which there exists a perturbation of the vertices (each by a magnitude <= &epsilon;) for which this perturbation is non-overlapping. 

For convenience, when describing a manifold as self-overlapping, what we mean precisely is: not &epsilon;-valid. &epsilon; is known as the manifold's precision, which is generally a bound on its accrued numerical error rather than the precision of its floating-point representation. This definition applies equally to 3D manifolds and 2D polygons.

By this definition, the inputs and results are considered approximate, bounded by their respective precisions which are tracked internally. Therefore, any geometric differences within this precision are considered "in the noise" and are not considered to affect the geometric validity of the result. This is used extensively by the triangulation and degenerate removal steps to simplify the manifold and increase robustness of the algorithm. 

## Removing self-overlaps

Of course wouldn't it be great to remove the overlaps from a single mesh rather than just between two independent meshes? Yes it would, but [Julian Smith](https://github.com/elalish/manifold/blob/master/docs/RobustBoolean.pdf) describes why his Boolean algorithm cannot be applied to the single mesh case. A sweep plane algorithm should be capable of this, but it won't be as parallelizable or simple, but it's still on my [road map](#road-map).

# Polygon triangulation

This mesh Boolean algorithm takes as input triangle meshes, but in its natural form, returns a polygonal mesh. Since the purpose here is to  cycle back into further Boolean calculations, this necessitates the triangulation of these polygonal faces. This has turned out to be perhaps the trickiest part of this whole Boolean algorithm, in part because it was largely glossed over in the original paper. 

## Prior art

Why so tricky? A number of polygon triangulators exist, in both open and closed source. I had hoped to use one, but determined that in fact none of them met my needs. Probably the most promising was [FIST](https://www.cosy.sbg.ac.at/~held/projects/triang/triang.html), but it does not maintain manifoldness because instead of respecting the input edge orientation, it determines the orientation itself based on how it finds the contours to encapsulate each other. 

Also promising was [Earcut](https://github.com/mapbox/earcut.hpp), based on Dave Eberly's code and [writeup](https://www.geometrictools.com/Documentation/TriangulationByEarClipping.pdf), but the problem here is in the handling of degenerate cases and self-intersections. The Boolean is robust to, and tends to generate, degenerate shapes (e.g. zero-length edges, coincident edges/faces, etc). Therefore it is critical that the triangulator take degenerate ([&epsilon;-valid](#overlaps)) polygons (and these are not necessarily simple polygons either; any depth of nested contours is possible) and output an &epsilon;-valid triangulation. This is a problem I have not seen any polygon triangulator attempt to solve. Usually they throw up their hands when self-intersection is detected, which is usually a toss-up in the case of degeneracy.

## My solution

The triangulators linked above work by ear-clipping, which is a method of triangulating a simple polygon that is fairly straight-forward. However, in order to handle non-simple polygons, they must first keyhole the contours together to form a simple polygon. Unfortunately this key-holing step is where most of the code complexity comes in, and tends to be the source of most of the bugs. I opted to solve polygon triangulation using [monotone subdivision](https://github.com/elalish/manifold/blob/master/docs/Triangulation.pdf) instead, which is a sweep-line algorithm. It has the advantage of being O(*n*log*n*) instead of O(*n*<sup>2</sup>) like ear-clipping. Some say it is more complicated than ear-clipping, but I would say perhaps not more complicated than key-holing, at least if one is going for a solution robust to degeneracies. 

The trouble with &epsilon;-valid input is that the triangulator effectively has to find a valid perturbation, and this perturbation affects things like sweep-line ordering. Therefore my version of monotone subdivision actually runs the sweep-line forwards and backwards, where the first pass reorders the degenerate points based on non-degenerate geometry that may be distantly-connected, while the second pass does the subdivision based on the now valid perturbation. Unlike Smith's work on polygonal manifolds, I don't think I can prove this triangulator never fails, but it is exceptionally robust from having a lot of truly hideous degenerate polygons with lots of holes thrown at it by the Boolean op. Even so, I eventually realized that the degenerates would just keep piling up as more Boolean operations were strung together and I'd never get robustness or clean output unless I removed them. 

# Degenerate removal

# Vertex properties

# Smooth mesh interpolation

