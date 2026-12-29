/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_cc3d - 3D cell complex.
 */

#ifndef __ZEO_CC3D_H__
#define __ZEO_CC3D_H__

#include <zeo/zeo_ph3d.h>

__BEGIN_DECLS

/*! \struct zCC3D
 * \brief 3D cell complex.
 *
 * zCC3D, which stands for "Cell Complex", partitions an axis-aligned box called the universe into
 * convex polyhedral cells. Each cell is labeled as either solid or void, and a solid, which might
 * be non-convex, is represented by the union of solid cells. Every face is shared by the two cells
 * on its both sides (or one cell on the boundary of the universe), so that the boundary of the
 * solid, which consists of the faces between solid and void cells, is always closed.
 *
 * Cells are cut by a plane based on the topology-oriented method proposed by Sugihara et al.:
 *   K. Sugihara, M. Iri, H. Inagaki and T. Imai, Topology-Oriented Implementation - An Approach
 *   to Robust Geometric Algorithms, Algorithmica, 27(1):5-20, 2000.
 * The combinatorial structure is kept consistent regardless of numerical errors.
 *
 * In C++, zCC3D() is empty, and has to be created by create() or fromXXX() before operations.
 * zCC3D(universe) creates a cell complex of a single void cell (see zCC3DCreate()). It throws
 * std::invalid_argument if \a universe is degenerate, and std::bad_alloc if it fails to allocate
 * memory. The destructor destroys the cell complex. A cell complex cannot be copied, while it can be
 * moved. The methods return the same with the corresponding functions, where create() and fromXXX()
 * destroy the previous cell complex in advance, and toPH3D() and cutXXX() destroy the previous
 * polyhedron to be output in advance. The polyhedra to be input and output of cutXXX() have to be
 * different from each other. init() does not free anything.
 */
typedef struct{
  zVec3D p;    /*!< position */
  /*! \cond */
  int _stamp;  /* stamp of the side with respect to a cutting plane */
  int _side;   /* side with respect to a cutting plane */
  int _visit;  /* stamp of visit */
  int _on;     /* identifier of the cutting plane on which the vertex was made */
  /*! \endcond */
} zCC3DVert;

/* The boundary of each cell is represented by half-edges. A face has two sides, each of which is
 * a loop of half-edges belonging to the cell on that side. */
typedef struct{
  int org;     /*!< origin vertex */
  int next;    /*!< next half-edge on the same side of the face */
  int prev;    /*!< previous half-edge on the same side of the face */
  int twin;    /*!< opposite half-edge on the adjacent face of the same cell */
  int mate;    /*!< opposite half-edge on the other side of the same face (-1 if none) */
  int face;    /*!< face */
  int side;    /*!< side of the face (0 or 1) */
  /*! \cond */
  int _aux;    /* auxiliary */
  /*! \endcond */
} zCC3DHalfEdge;

typedef struct{
  int cell[2]; /*!< cells behind and in front of the face (-1 for outside of the universe) */
  int he[2];   /*!< a half-edge on each side of the face (-1 for outside of the universe) */
  int tag;     /*!< identifier of the operation that created the face (0 for the universe) */
} zCC3DFace;

typedef struct{
  int he;        /*!< a half-edge on the boundary of the cell */
  bool solid;    /*!< solid or void */
  zAABox3D aabb; /*!< axis-aligned bounding box (might be larger than the cell) */
  /*! \cond */
  bool _cand;    /* candidate to be inside of a polyhedron */
  /*! \endcond */
} zCC3DCell;

/* arrays of vertices, half-edges, faces and cells */
ZEDA_DEF_ARRAY_CLASS( zCC3DVertArray, zCC3DVert );
ZEDA_DEF_ARRAY_CLASS( zCC3DHalfEdgeArray, zCC3DHalfEdge );
ZEDA_DEF_ARRAY_CLASS( zCC3DFaceArray, zCC3DFace );
ZEDA_DEF_ARRAY_CLASS( zCC3DCellArray, zCC3DCell );

/*! \cond */
#define _ZEO_CC3D_WS_NUM 8
/*! \endcond */

ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zCC3D ){
  zAABox3D universe;       /*!< universe */
  double tol;              /*!< tolerance relative to the size of the universe */
  zCC3DVertArray vert;     /*!< array of vertices */
  zCC3DHalfEdgeArray he;   /*!< array of half-edges */
  zCC3DFaceArray face;     /*!< array of faces */
  zCC3DCellArray cell;     /*!< array of cells */
  /*! \cond */
  int _stamp;
  int _tag;
  int _plane;                      /* identifier of the current cutting plane */
  bool _useon;                     /* flag to reuse vertices on the cutting plane */
  int _corner[8];                  /* corners of the universe */
  zIndexStruct _ws[_ZEO_CC3D_WS_NUM]; /* workspaces reused in operations */
  /*! \endcond */
#ifdef __cplusplus
  zCC3D();
  explicit zCC3D(const zAABox3D &_universe);
  zCC3D(const zCC3D &) = delete;
  zCC3D(zCC3D &&src) noexcept;
  zCC3D &operator=(const zCC3D &) = delete;
  ~zCC3D();
  zCC3D *init();
  zCC3D *create(const zAABox3D *_universe);
  zCC3D *create(const zAABox3D &_universe);
  zCC3D *fromPH3D(const zPH3D *ph);
  zCC3D *fromPH3D(const zPH3D &ph);
  zCC3D *fromPH3DConvex(const zPH3D *ph);
  zCC3D *fromPH3DConvex(const zPH3D &ph);
  zCC3D *fromPH3DNonconvex(const zPH3D *ph);
  zCC3D *fromPH3DNonconvex(const zPH3D &ph);
  zCC3D *fromAABox3D(const zAABox3D *box);
  zCC3D *fromAABox3D(const zAABox3D &box);
  void destroy();
  int vertNum() const;
  int faceNum() const;
  int cellNum() const;
  bool cellIsSolid(int i) const;
  zCC3D *cutByPlane3D(const zPlane3D *plane);
  zCC3D *cutByPlane3D(const zPlane3D &plane);
  zCC3D *merge(const zPH3D *ph);
  zCC3D *merge(const zPH3D &ph);
  zCC3D *mergeConvex(const zPH3D *ph);
  zCC3D *mergeConvex(const zPH3D &ph);
  zCC3D *mergeNonconvex(const zPH3D *ph);
  zCC3D *mergeNonconvex(const zPH3D &ph);
  zCC3D *subtract(const zPH3D *ph);
  zCC3D *subtract(const zPH3D &ph);
  zCC3D *subtractConvex(const zPH3D *ph);
  zCC3D *subtractConvex(const zPH3D &ph);
  zCC3D *subtractNonconvex(const zPH3D *ph);
  zCC3D *subtractNonconvex(const zPH3D &ph);
  zCC3D *intersect(const zPH3D *ph);
  zCC3D *intersect(const zPH3D &ph);
  zCC3D *intersectConvex(const zPH3D *ph);
  zCC3D *intersectConvex(const zPH3D &ph);
  zCC3D *intersectNonconvex(const zPH3D *ph);
  zCC3D *intersectNonconvex(const zPH3D &ph);
  zPH3D *toPH3D(zPH3D *ph);
  zPH3D *cut(const zPH3D *ph, zPH3D *cutph);
  zPH3D *cut(const zPH3D &ph, zPH3D *cutph);
  zPH3D *cutConvex(const zPH3D *ph, zPH3D *cutph);
  zPH3D *cutConvex(const zPH3D &ph, zPH3D *cutph);
  zPH3D *cutNonconvex(const zPH3D *ph, zPH3D *cutph);
  zPH3D *cutNonconvex(const zPH3D &ph, zPH3D *cutph);
  double volume() const;
  zVec3D *barycenter(zVec3D *c) const;
  zVec3D barycenter() const;
  zVec3D *areaNormalVec(zVec3D *norm) const;
  zVec3D areaNormalVec() const;
  bool check();
#endif /* __cplusplus */
};

#define zCC3DVertNum(cc)       zArraySize(&(cc)->vert)
#define zCC3DFaceNum(cc)       zArraySize(&(cc)->face)
#define zCC3DCellNum(cc)       zArraySize(&(cc)->cell)
#define zCC3DVert(cc,i)        ( &zArrayElemNC(&(cc)->vert,i)->p )
#define zCC3DFace(cc,i)        zArrayElemNC(&(cc)->face,i)
#define zCC3DCell(cc,i)        zArrayElemNC(&(cc)->cell,i)
#define zCC3DCellIsSolid(cc,i) zCC3DCell(cc,i)->solid

/*! \brief initialize, create and destroy a 3D cell complex.
 *
 * zCC3DInit() initializes a 3D cell complex \a cc as empty.
 *
 * zCC3DCreate() creates a 3D cell complex \a cc which consists of a single void cell that occupies
 * the universe \a universe. The universe is automatically enlarged when a polyhedron out of it is
 * merged.
 *
 * zCC3DFromPH3D() creates a 3D cell complex \a cc from a polyhedron \a ph, which has to satisfy
 * the same condition with that for the operations below. The universe is the axis-aligned bounding
 * box of \a ph enlarged by the maximum width of the box on every side.
 * zCC3DFromPH3DConvex() and zCC3DFromPH3DNonconvex() do the same thing for a convex polyhedron and
 * a general polyhedron, respectively, without checking \a ph (see the operations below).
 *
 * zCC3DFromAABox3D() creates a 3D cell complex \a cc whose solid is an axis-aligned box \a box.
 * The universe is \a box enlarged by the maximum width of it on every side. It is useful to compute
 * the intersection of polyhedra efficiently, since zCC3DIntersect() and its versions only process
 * the faces of a polyhedron near the solid. Namely, the intersection of two polyhedra is computed by
 * intersecting the solid made from the intersection of their bounding boxes (see zIntersectPH3DBox())
 * with them one after the other. The box should be slightly enlarged, so that a face of a polyhedron
 * does not lie on that of the box.
 *
 * zCC3DDestroy() destroys \a cc, freeing the internal memory.
 * \return
 * zCC3DInit() returns a pointer \a cc.
 * zCC3DCreate(), zCC3DFromPH3D(), zCC3DFromPH3DConvex(), zCC3DFromPH3DNonconvex() and
 * zCC3DFromAABox3D() return a pointer \a cc if they succeed. Otherwise, they return the null pointer.
 * zCC3DDestroy() returns no value.
 */
__ZEO_EXPORT zCC3D *zCC3DInit(zCC3D *cc);
__ZEO_EXPORT zCC3D *zCC3DCreate(zCC3D *cc, const zAABox3D *universe);
__ZEO_EXPORT zCC3D *zCC3DFromPH3D(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DFromPH3DConvex(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DFromPH3DNonconvex(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DFromAABox3D(zCC3D *cc, const zAABox3D *box);
__ZEO_EXPORT void zCC3DDestroy(zCC3D *cc);

/*! \brief operations of a 3D cell complex.
 *
 * The following functions directly modify the solid represented by a 3D cell complex \a cc. A
 * polyhedron \a ph can be non-convex, but has to be closed (see zPH3DIsClosed()), have faces oriented
 * outward, and not intersect itself.
 *
 * zCC3DCutByPlane3D() cuts the solid by a plane \a plane, and leaves the part behind the plane,
 * namely, the opposite side to which the normal vector of \a plane directs.
 *
 * zCC3DMerge() merges \a ph to the solid. If \a ph sticks out of the universe, the universe is
 * enlarged to include \a ph.
 *
 * zCC3DSubtract() subtracts \a ph from the solid.
 *
 * zCC3DIntersect() makes the intersection of the solid and \a ph, namely, cuts the solid by \a ph
 * and leaves the part inside of \a ph.
 *
 * zCC3DMerge(), zCC3DSubtract() and zCC3DIntersect() check if \a ph is closed and has faces oriented
 * outward, and also check if it is convex (see zPH3DIsConvex()) to choose either of the following
 * versions. The self-intersection is not checked.
 *
 * zCC3DMergeConvex(), zCC3DSubtractConvex() and zCC3DIntersectConvex() are versions for a convex
 * polyhedron, and zCC3DMergeNonconvex(), zCC3DSubtractNonconvex() and zCC3DIntersectNonconvex() are
 * those for a general polyhedron. They do not check \a ph, so that they are faster when the condition
 * on \a ph is known in advance, e.g., when the same polyhedron is used repeatedly. The results for
 * \a ph that does not satisfy the condition are not guaranteed. The versions for a general polyhedron
 * also work for a convex polyhedron, but take more time than those for a convex polyhedron.
 * \return
 * These functions return a pointer \a cc if they succeed. If \a ph does not satisfy the condition
 * (only for zCC3DMerge(), zCC3DSubtract() and zCC3DIntersect()), if they fail to allocate memory, or
 * if they find an inconsistency of the internal data, they return the null pointer.
 */
__ZEO_EXPORT zCC3D *zCC3DCutByPlane3D(zCC3D *cc, const zPlane3D *plane);
__ZEO_EXPORT zCC3D *zCC3DMerge(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DMergeConvex(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DMergeNonconvex(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DSubtract(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DSubtractConvex(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DSubtractNonconvex(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DIntersect(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DIntersectConvex(zCC3D *cc, const zPH3D *ph);
__ZEO_EXPORT zCC3D *zCC3DIntersectNonconvex(zCC3D *cc, const zPH3D *ph);

/*! \brief convert a 3D cell complex to a polyhedron.
 *
 * zCC3DToPH3D() converts the boundary of the solid represented by a 3D cell complex \a cc to a
 * polyhedron \a ph. The boundary consists of the faces between solid and void cells, which are
 * divided into triangles. The result is a closed polyhedron (see zPH3DIsClosed()), which might be
 * non-convex or consist of more than one components. It might have an edge shared by four or more
 * faces, along which two parts of the solid touch each other, and degenerate triangles, if the cell
 * complex has almost identical vertices.
 * \return
 * zCC3DToPH3D() returns a pointer \a ph if it succeeds. If the solid is empty or it fails to
 * allocate memory, it returns the null pointer.
 */
__ZEO_EXPORT zPH3D *zCC3DToPH3D(zCC3D *cc, zPH3D *ph);

/*! \brief cut a solid by a polyhedron.
 *
 * zCC3DCut() cuts the surface of the solid represented by a 3D cell complex \a cc by a polyhedron
 * \a ph, which has to satisfy the same condition with that for zCC3DSubtract(). Namely, it
 * subtracts \a ph from the solid in the same way with zCC3DSubtract(), and converts the boundary of
 * the result except the part made by \a ph to a polyhedron \a cut. \a cut is the part of the
 * surface of the original solid outside of \a ph, which is open in general, e.g., a vessel.
 * The part of the surface on which a face of \a ph lies is included in \a cut.
 * \a cc keeps the result of the subtraction.
 *
 * zCC3DCutConvex() and zCC3DCutNonconvex() do the same thing for a convex polyhedron and a general
 * polyhedron, respectively, without checking \a ph, as zCC3DSubtractConvex() and
 * zCC3DSubtractNonconvex() do.
 * \return
 * zCC3DCut(), zCC3DCutConvex() and zCC3DCutNonconvex() return a pointer \a cut if they succeed. If
 * \a cut is empty, if \a ph does not satisfy the condition (only for zCC3DCut()), or if they fail to
 * allocate memory or find an inconsistency of the internal data, they return the null pointer.
 */
__ZEO_EXPORT zPH3D *zCC3DCut(zCC3D *cc, const zPH3D *ph, zPH3D *cut);
__ZEO_EXPORT zPH3D *zCC3DCutConvex(zCC3D *cc, const zPH3D *ph, zPH3D *cut);
__ZEO_EXPORT zPH3D *zCC3DCutNonconvex(zCC3D *cc, const zPH3D *ph, zPH3D *cut);

/*! \brief volume, barycenter and area normal vector of a solid.
 *
 * zCC3DVolume() calculates the volume of the solid represented by a 3D cell complex \a cc.
 *
 * zCC3DBarycenter() calculates the barycenter of the solid represented by \a cc. The result is put
 * where \a c points.
 *
 * zCC3DAreaNormalVec() calculates the area normal vector of the part of the boundary of the solid
 * represented by \a cc made by the last operation, namely, the sum of the normal vectors of the
 * faces multiplied by their areas. The normal vectors are directed outward from the solid. For
 * example, after zCC3DIntersect() or its versions with a polyhedron, it is that of the faces of the
 * polyhedron inside of the original solid. The result is put where \a norm points.
 * \return
 * zCC3DVolume() returns the volume calculated.
 * zCC3DBarycenter() returns a pointer \a c. If the solid is empty, it returns the null pointer, and
 * \a c is set for the zero vector.
 * zCC3DAreaNormalVec() returns a pointer \a norm. If no part of the boundary is made by the last
 * operation, it returns the null pointer, and \a norm is set for the zero vector.
 */
__ZEO_EXPORT double zCC3DVolume(const zCC3D *cc);
__ZEO_EXPORT zVec3D *zCC3DBarycenter(const zCC3D *cc, zVec3D *c);
__ZEO_EXPORT zVec3D *zCC3DAreaNormalVec(const zCC3D *cc, zVec3D *norm);

/*! \brief check the consistency of a 3D cell complex.
 *
 * zCC3DCheck() checks the consistency of the combinatorial structure of a 3D cell complex \a cc.
 * Namely, every cell is a closed polyhedron of genus zero, every face is referred from the cells
 * on its both sides, and the cell complex is not corrupted.
 * \return
 * zCC3DCheck() returns the true value if \a cc is consistent. Otherwise, it returns the false value.
 */
__ZEO_EXPORT bool zCC3DCheck(zCC3D *cc);

/*! \brief default tolerance of concavity for convex decomposition */
#define ZEO_CONVEX_DECOMP_TOL_DEFAULT ( 0.05 )

/*! \brief convex decomposition of a 3D polyhedron.
 *
 * zPH3DConvexDecomp() decomposes a 3D polyhedron \a ph into convex polyhedra. The result is stored as a
 * list of polyhedra pointed by \a list.
 * \a tol is the tolerance of concavity, namely, the distance between the surfaces of a part of \a ph and
 * the convex hull of it. It is a ratio to half of the longest side of the axis-aligned bounding box of
 * \a ph. ZEO_CONVEX_DECOMP_TOL_DEFAULT is a standard value.
 * If \a tol is positive, the convex polyhedra cover \a ph, stick out of \a ph approximately within the
 * tolerance, and might overlap each other. The smaller \a tol is, the more polyhedra are made. Vertices
 * that hardly affect the shapes are removed, so that \a ph might also stick out of the convex polyhedra
 * within a thousandth of the tolerance.
 * If \a tol is zero or negative, the convex polyhedra exactly fill \a ph without overlapping each other.
 * It might make a huge number of polyhedra from a shape with curved surfaces.
 * The decomposition is not unique. The number of polyhedra is reduced heuristically, while it is not
 * necessarily the minimum.
 * \a ph has to be closed (see zPH3DIsClosed()), have faces oriented outward, and not intersect itself.
 * If faces of \a ph do not share vertices, apply zPH3DMergeVert() in advance.
 * \return
 * zPH3DConvexDecomp() returns the true value if it succeeds. It returns the false value and makes
 * \a list empty if \a ph does not satisfy the above conditions, or if it fails to allocate memory.
 */
__ZEO_EXPORT bool zPH3DConvexDecomp(const zPH3D *ph, zPH3DList *list, double tol);

__END_DECLS

#ifdef __cplusplus
/* C++ methods */
inline zCC3D::zCC3D(){ zCC3DInit( this ); }
inline zCC3D::zCC3D(const zAABox3D &_universe) : zCC3D(){
  if( !( _universe.min.c.x < _universe.max.c.x && _universe.min.c.y < _universe.max.c.y && _universe.min.c.z < _universe.max.c.z ) )
    throw std::invalid_argument( "zCC3D: degenerate universe" );
  if( !zCC3DCreate( this, &_universe ) ) throw std::bad_alloc();
}
inline zCC3D::zCC3D(zCC3D &&src) noexcept : zCC3D(){
  zAABox3DCopy( &src.universe, &universe );
  tol = src.tol;
  zArrayMoveTo( &src.vert, &vert );
  zArrayMoveTo( &src.he, &he );
  zArrayMoveTo( &src.face, &face );
  zArrayMoveTo( &src.cell, &cell );
  _stamp = src._stamp;
  _tag = src._tag;
  _plane = src._plane;
  _useon = src._useon;
  for( int i=0; i<8; i++ ) _corner[i] = src._corner[i];
  zCC3DDestroy( &src ); /* workspaces are not moved */
}
inline zCC3D::~zCC3D(){ zCC3DDestroy( this ); }
inline zCC3D *zCC3D::init(){ return zCC3DInit( this ); }
inline zCC3D *zCC3D::create(const zAABox3D *_universe){
  zAABox3D tmp;
  zAABox3DCopy( _universe, &tmp ); /* might be the universe of this cell complex */
  zCC3DDestroy( this );
  return zCC3DCreate( this, &tmp );
}
inline zCC3D *zCC3D::create(const zAABox3D &_universe){ return create( &_universe ); }
inline zCC3D *zCC3D::fromPH3D(const zPH3D *ph){ zCC3DDestroy( this ); return zCC3DFromPH3D( this, ph ); }
inline zCC3D *zCC3D::fromPH3D(const zPH3D &ph){ return fromPH3D( &ph ); }
inline zCC3D *zCC3D::fromPH3DConvex(const zPH3D *ph){ zCC3DDestroy( this ); return zCC3DFromPH3DConvex( this, ph ); }
inline zCC3D *zCC3D::fromPH3DConvex(const zPH3D &ph){ return fromPH3DConvex( &ph ); }
inline zCC3D *zCC3D::fromPH3DNonconvex(const zPH3D *ph){ zCC3DDestroy( this ); return zCC3DFromPH3DNonconvex( this, ph ); }
inline zCC3D *zCC3D::fromPH3DNonconvex(const zPH3D &ph){ return fromPH3DNonconvex( &ph ); }
inline zCC3D *zCC3D::fromAABox3D(const zAABox3D *box){
  zAABox3D tmp;
  zAABox3DCopy( box, &tmp ); /* might be the universe of this cell complex */
  zCC3DDestroy( this );
  return zCC3DFromAABox3D( this, &tmp );
}
inline zCC3D *zCC3D::fromAABox3D(const zAABox3D &box){ return fromAABox3D( &box ); }
inline void zCC3D::destroy(){ zCC3DDestroy( this ); }
inline int zCC3D::vertNum() const { return zCC3DVertNum( this ); }
inline int zCC3D::faceNum() const { return zCC3DFaceNum( this ); }
inline int zCC3D::cellNum() const { return zCC3DCellNum( this ); }
inline bool zCC3D::cellIsSolid(int i) const { return zArrayPosIsValid( &cell, i ) && zCC3DCellIsSolid( this, i ); }
inline zCC3D *zCC3D::cutByPlane3D(const zPlane3D *plane){ return zCC3DCutByPlane3D( this, plane ); }
inline zCC3D *zCC3D::cutByPlane3D(const zPlane3D &plane){ return zCC3DCutByPlane3D( this, &plane ); }
inline zCC3D *zCC3D::merge(const zPH3D *ph){ return zCC3DMerge( this, ph ); }
inline zCC3D *zCC3D::merge(const zPH3D &ph){ return zCC3DMerge( this, &ph ); }
inline zCC3D *zCC3D::mergeConvex(const zPH3D *ph){ return zCC3DMergeConvex( this, ph ); }
inline zCC3D *zCC3D::mergeConvex(const zPH3D &ph){ return zCC3DMergeConvex( this, &ph ); }
inline zCC3D *zCC3D::mergeNonconvex(const zPH3D *ph){ return zCC3DMergeNonconvex( this, ph ); }
inline zCC3D *zCC3D::mergeNonconvex(const zPH3D &ph){ return zCC3DMergeNonconvex( this, &ph ); }
inline zCC3D *zCC3D::subtract(const zPH3D *ph){ return zCC3DSubtract( this, ph ); }
inline zCC3D *zCC3D::subtract(const zPH3D &ph){ return zCC3DSubtract( this, &ph ); }
inline zCC3D *zCC3D::subtractConvex(const zPH3D *ph){ return zCC3DSubtractConvex( this, ph ); }
inline zCC3D *zCC3D::subtractConvex(const zPH3D &ph){ return zCC3DSubtractConvex( this, &ph ); }
inline zCC3D *zCC3D::subtractNonconvex(const zPH3D *ph){ return zCC3DSubtractNonconvex( this, ph ); }
inline zCC3D *zCC3D::subtractNonconvex(const zPH3D &ph){ return zCC3DSubtractNonconvex( this, &ph ); }
inline zCC3D *zCC3D::intersect(const zPH3D *ph){ return zCC3DIntersect( this, ph ); }
inline zCC3D *zCC3D::intersect(const zPH3D &ph){ return zCC3DIntersect( this, &ph ); }
inline zCC3D *zCC3D::intersectConvex(const zPH3D *ph){ return zCC3DIntersectConvex( this, ph ); }
inline zCC3D *zCC3D::intersectConvex(const zPH3D &ph){ return zCC3DIntersectConvex( this, &ph ); }
inline zCC3D *zCC3D::intersectNonconvex(const zPH3D *ph){ return zCC3DIntersectNonconvex( this, ph ); }
inline zCC3D *zCC3D::intersectNonconvex(const zPH3D &ph){ return zCC3DIntersectNonconvex( this, &ph ); }
inline zPH3D *zCC3D::toPH3D(zPH3D *ph){ zPH3DDestroy( ph ); return zCC3DToPH3D( this, ph ); }
inline zPH3D *zCC3D::cut(const zPH3D *ph, zPH3D *cutph){ zPH3DDestroy( cutph ); return zCC3DCut( this, ph, cutph ); }
inline zPH3D *zCC3D::cut(const zPH3D &ph, zPH3D *cutph){ return cut( &ph, cutph ); }
inline zPH3D *zCC3D::cutConvex(const zPH3D *ph, zPH3D *cutph){ zPH3DDestroy( cutph ); return zCC3DCutConvex( this, ph, cutph ); }
inline zPH3D *zCC3D::cutConvex(const zPH3D &ph, zPH3D *cutph){ return cutConvex( &ph, cutph ); }
inline zPH3D *zCC3D::cutNonconvex(const zPH3D *ph, zPH3D *cutph){ zPH3DDestroy( cutph ); return zCC3DCutNonconvex( this, ph, cutph ); }
inline zPH3D *zCC3D::cutNonconvex(const zPH3D &ph, zPH3D *cutph){ return cutNonconvex( &ph, cutph ); }
inline double zCC3D::volume() const { return zCC3DVolume( this ); }
inline zVec3D *zCC3D::barycenter(zVec3D *c) const { return zCC3DBarycenter( this, c ); }
inline zVec3D zCC3D::barycenter() const { zVec3D c; zCC3DBarycenter( this, &c ); return c; }
inline zVec3D *zCC3D::areaNormalVec(zVec3D *norm) const { return zCC3DAreaNormalVec( this, norm ); }
inline zVec3D zCC3D::areaNormalVec() const { zVec3D norm; zCC3DAreaNormalVec( this, &norm ); return norm; }
inline bool zCC3D::check(){ return zCC3DCheck( this ); }

namespace zeo { namespace cc3d {
inline bool convexDecomp(const zPH3D *ph, zPH3DList *list, double tol = ZEO_CONVEX_DECOMP_TOL_DEFAULT){ zPH3DListDestroy( list ); return zPH3DConvexDecomp( ph, list, tol ); }
} } /* namespace zeo::cc3d */
#endif /* __cplusplus */

#endif /* __ZEO_CC3D_H__ */
