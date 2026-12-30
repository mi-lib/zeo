/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_ph3d - polyhedron
 */

#ifndef __ZEO_PH3D_H__
#define __ZEO_PH3D_H__

#include <zeo/zeo_vec3d_data.h>

/*! \struct zPH3D
 * \brief 3D polyhedron class.
 *
 * In C++, clone(), mirror(), scale(), flip() and mergeVert() destroy the previous contents of the given destination.
 * alloc(), createPrism(), createPyramid(), createTorus(), createLathe(), fromZTK(), readSTL(), readPLY(),
 * readOBJ() and readDAE() destroy the previous contents of the polyhedron if they succeed, and keep them
 * otherwise. allocVert() and allocFace() free the previous vertices and faces, respectively. writeSTL() and writePLY() write files in ASCII formats, while
 * writePLYBin() does in the binary format.
 */
ZDEF_STRUCT( __ZEO_CLASS_EXPORT, zPH3D ){
  zVec3DArray vert_array;
  zTri3DArray face_array;
#ifdef __cplusplus
 public:
  zPH3D();
  ~zPH3D();
  int numVert() const;
  int numFace() const;
  zVec3D *vert(int i);
  const zVec3D *vert(int i) const;
  zTri3D *face(int i);
  const zTri3D *face(int i) const;
  zVec3D *faceVert(int i, int j);
  const zVec3D *faceVert(int i, int j) const;
  zVec3D *faceNorm(int i);
  const zVec3D *faceNorm(int i) const;
  zPH3D *init();
  bool allocVert(int num);
  bool allocFace(int num);
  zPH3D *alloc(int num_vert, int num_face);
  void destroy();
  zPH3D *clone(zPH3D *dest) const;
  zPH3D *clone(zPH3D &dest) const;
  zPH3D *mirror(zPH3D *dest, zAxis axis = zY) const;
  zPH3D *mirror(zPH3D &dest, zAxis axis = zY) const;
  zPH3D *scale(zPH3D *dest, double scale) const;
  zPH3D *scale(zPH3D &dest, double scale) const;
  zPH3D *scale(double scale);
  zPH3D *flip(zPH3D *dest) const;
  zPH3D *flip(zPH3D &dest) const;
  zPH3D *flip();
  zPH3D *mergeVert(zPH3D *dest, double tol) const;
  zPH3D *mergeVert(zPH3D &dest, double tol) const;
  zPH3D *mergeVert(double tol);
  zPH3D *xform(const zFrame3D *frame, zPH3D *dest) const;
  zPH3D *xform(const zFrame3D &frame, zPH3D &dest) const;
  zPH3D *xformInv(const zFrame3D *frame, zPH3D *dest) const;
  zPH3D *xformInv(const zFrame3D &frame, zPH3D &dest) const;
  const zVec3D *contigVert(const zVec3D *point, double *distance) const;
  const zVec3D *contigVert(const zVec3D &point, double *distance) const;
  double closest(const zVec3D *point, zVec3D *closestpoint) const;
  double closest(const zVec3D &point, zVec3D *closestpoint) const;
  double signedClosest(const zVec3D *point, zVec3D *closestpoint) const;
  double signedClosest(const zVec3D &point, zVec3D *closestpoint) const;
  double boundaryClosest(const zVec3D *point, zVec3D *closestpoint) const;
  double boundaryClosest(const zVec3D &point, zVec3D *closestpoint) const;
  double distanceFromPoint(const zVec3D *point) const;
  double distanceFromPoint(const zVec3D &point) const;
  double signedDistanceFromPoint(const zVec3D *point) const;
  double signedDistanceFromPoint(const zVec3D &point) const;
  bool pointIsInside(const zVec3D *point, double margin) const;
  bool pointIsInside(const zVec3D &point, double margin) const;
  int fillSphere(zSphere3DList *list, double fillratio, double tol) const;
  int fillSphere(zSphere3DList &list, double fillratio, double tol) const;
  double volume() const;
  zVec3D *barycenter(zVec3D *center) const;
  zVec3D barycenter() const;
  zMat3D *inertia(double density, zMat3D *_inertia) const;
  zMat3D inertia(double density) const;
  zMat3D *inertiaMass(double mass, zMat3D *_inertia) const;
  zMat3D inertiaMass(double mass) const;
  zMat3D *baryInertia(double density, zMat3D *_inertia) const;
  zMat3D baryInertia(double density) const;
  zMat3D *baryInertiaMass(double mass, zMat3D *_inertia) const;
  zMat3D baryInertiaMass(double mass) const;
  zAABox3D *aabb(zAABox3D *box) const;
  zAABox3D aabb() const;
  bool isClosed() const;
  bool isConvex() const;
  zPH3D *createPrism(const zVec3D bottom[], int n, const zVec3D *shift);
  zPH3D *createPrism(const zVec3D bottom[], int n, const zVec3D &shift);
  zPH3D *createPyramid(const zVec3D bottom[], int n, const zVec3D *vert);
  zPH3D *createPyramid(const zVec3D bottom[], int n, const zVec3D &vert);
  zPH3D *createTorus(const zVec3D loop[], int n, int div, const zVec3D *center, const zVec3D *axis);
  zPH3D *createTorus(const zVec3D loop[], int n, int div, const zVec3D &center, const zVec3D &axis);
  zPH3D *createLathe(const zVec3D rim[], int n, int div, const zVec3D *center, const zVec3D *axis);
  zPH3D *createLathe(const zVec3D rim[], int n, int div, const zVec3D &center, const zVec3D &axis);
  zPH3D *fromZTK(ZTK *ztk);
  void fprintZTK(FILE *fp = stdout) const;
  zPH3D *readSTL(const char *filename);
  zPH3D *readPLY(const char *filename);
  zPH3D *readOBJ(const char *filename);
#ifdef __ZEO_USE_DAE
  zPH3D *readDAE(const char *filename);
#endif /* __ZEO_USE_DAE */
  void writeSTL(const char *filename, const char *shapename = "") const;
  bool writePLY(const char *filename) const;
  bool writePLYBin(const char *filename) const;
 private:
  zPH3D *moveto(zPH3D &) noexcept; /* replace the contents of another */
#endif
};

__BEGIN_DECLS

#define zPH3DVertArray(ph)    ( &(ph)->vert_array )
#define zPH3DVertNum(ph)      zArraySize(zPH3DVertArray(ph))
#define zPH3DVertBuf(ph)      zArrayBuf(zPH3DVertArray(ph))
#define zPH3DVert(ph,i)       zArrayElemNC(zPH3DVertArray(ph),i)
#define zPH3DSetVertNum(ph,n) ( zPH3DVertNum(ph) = (n) )
#define zPH3DSetVertBuf(ph,b) ( zPH3DVertBuf(ph) = (b) )

#define zPH3DFaceArray(ph)    ( &(ph)->face_array )
#define zPH3DFaceNum(ph)      zArraySize(zPH3DFaceArray(ph))
#define zPH3DFaceBuf(ph)      zArrayBuf(zPH3DFaceArray(ph))
#define zPH3DFace(ph,i)       zArrayElemNC(zPH3DFaceArray(ph),i)
#define zPH3DSetFaceNum(ph,n) ( zPH3DFaceNum(ph) = (n) )
#define zPH3DSetFaceBuf(ph,b) ( zPH3DFaceBuf(ph) = (b) )

#define zPH3DFaceVert(ph,i,j) zTri3DVert(zPH3DFace(ph,i),j)
#define zPH3DFaceNorm(ph,i)   zTri3DNorm(zPH3DFace(ph,i))

/*! \brief initialize a 3D polyhedron.
 *
 * zPH3DInit() initializes a 3D polyhedron \a ph by nullifying the array of vertices and faces of it.
 * \return
 * zPH3DInit() returns a pointer \a ph.
 */
__ZEO_EXPORT zPH3D *zPH3DInit(zPH3D *ph);

/*! \brief allocate vertices and faces of a 3D polyhedron.
 *
 * zPH3DAllocVert() allocates memory for the array of vertices with the size \a num_vert of a 3D
 * polyhedron \a ph.
 *
 * zPH3DAllocFace() allocates memory for the array of faces with the size \a num_face of a 3D
 * polyhedron \a ph.
 *
 * zPH3DAlloc() allocates memory for the array of vertices with the size \a num_vert and triangular
 * faces with the size \a num_face of \a ph.
 * \return
 * zPH3DAllocVert() and zPH3DAllocFace() return the true value if they succeed to allocate memory.
 * Otherwise, they return the false value.
 *
 * zPH3DAlloc() returns a pointer \a ph if it succeeds to allocate memory. Otherwise, it returns the
 * null pointer.
 */
__ZEO_EXPORT bool zPH3DAllocVert(zPH3D *ph, int num_vert);
__ZEO_EXPORT bool zPH3DAllocFace(zPH3D *ph, int num_face);
__ZEO_EXPORT zPH3D *zPH3DAlloc(zPH3D *ph, int num_vert, int num_face);

/*! \brief destroy a 3D polyhedron.
 *
 * zPH3DDestroy() destroys a 3D polyhedron \a ph. Namely, it frees internal memory for vertices and
 * faces of \a ph.
 * \return
 * zPH3DDestroy() returns no value.
 */
__ZEO_EXPORT void zPH3DDestroy(zPH3D *ph);

/*! \brief copy a 3D polyhedron.
 *
 * zPH3DClone() clones a 3D polyhedron \a src to \a dest.
 *
 * zPH3DMirror() creates a 3D polyhedron \a dest which is a clone of \a src with all vertices mirrored
 * about the axis \a axis.
 *
 * zPH3DScale() creates a 3D polyhedron \a dest which is a clone of \a src with all vertices multiplied
 * by \a scale.
 *
 * zPH3DFlip() creates a 3D polyhedron \a dest which is a clone of \a src with all faces flipped.
 *
 * zPH3DScaleDRC() directly scales \a ph by multiplying all vertices by \a scale.
 *
 * zPH3DFlipDRC() directly flips all faces of \a ph.
 * \a dest.
 * \return
 * zPH3DClone(), zPH3DMirror(), zPH3DScale(), and zPH3DFlip() return a pointer \a dest.
 * zPH3DScaleDRC() and zPH3DFlipDRC() return a pointer \a ph.
 */
__ZEO_EXPORT zPH3D *zPH3DClone(const zPH3D *src, zPH3D *dest);
__ZEO_EXPORT zPH3D *zPH3DMirror(const zPH3D *src, zPH3D *dest, zAxis axis);
__ZEO_EXPORT zPH3D *zPH3DScale(const zPH3D *src, zPH3D *dest, double scale);
__ZEO_EXPORT zPH3D *zPH3DFlip(const zPH3D *src, zPH3D *dest);
__ZEO_EXPORT zPH3D *zPH3DScaleDRC(zPH3D *ph, double scale);
__ZEO_EXPORT zPH3D *zPH3DFlipDRC(zPH3D *ph);

/*! \brief merge vertices of a 3D polyhedron at the same position.
 *
 * zPH3DMergeVert() merges vertices of a 3D polyhedron \a src within a distance \a tol from each other,
 * so that faces that touch each other share vertices. Each vertex is merged into the closest one of the
 * preceding vertices that remain. Only vertices at exactly the same position are merged if \a tol is
 * zero. Faces that degenerate due to the merge are removed.
 * The result is put into \a dest.
 *
 * zPH3DMergeVertDRC() directly merges vertices of a 3D polyhedron \a ph in the same way. The arrays of
 * vertices and faces are reallocated, so that pointers to the previous ones become invalid.
 * \return
 * zPH3DMergeVert() and zPH3DMergeVertDRC() return pointers \a dest and \a ph, respectively, if they
 * succeed. If they fail to allocate memory, they return the null pointer, where \a ph is unchanged.
 * \notes
 * \a dest has to be different from \a src.
 */
__ZEO_EXPORT zPH3D *zPH3DMergeVert(const zPH3D *src, zPH3D *dest, double tol);
__ZEO_EXPORT zPH3D *zPH3DMergeVertDRC(zPH3D *ph, double tol);

/*! \brief transform coordinates of a 3D polyhedron.
 *
 * zPH3DXform() transforms coordinates of vertices of a 3D polyhedron \a src by a frame \a frame.
 * The result is put into \a dest.
 *
 * zPH3DXformInv() transforms coordinates of vertices of \a src by the inverse of a frame \a frame.
 * The result is put into \a dest.
 * \notes
 * \a dest has to have the same size of internal arrays with \a src.
 * \return
 * zPH3DXform() and zPH3DXformInv() return a pointer \a dest.
 */
__ZEO_EXPORT zPH3D *zPH3DXform(const zPH3D *src, const zFrame3D *frame, zPH3D *dest);
__ZEO_EXPORT zPH3D *zPH3DXformInv(const zPH3D *src, const zFrame3D *frame, zPH3D *dest);

/*! \brief return the contiguous vertex of a 3D polyhedron to a point.
 *
 * zPH3DContigVert() finds the closest vertex of a 3D polyhedron to the given point \a point.
 * The distance from \a point to the vertex is stored where \a distance points if it is not the null pointer.
 * \return
 * zPH3DContigVert() returns a pointer to the contiguous vertex of \a ph. If \a ph has no vertices, it
 * returns the null pointer and sets HUGE_VAL for the distance.
 */
__ZEO_EXPORT const zVec3D *zPH3DContigVert(const zPH3D *ph, const zVec3D *point, double *distance);

/*! \brief distance from a point to a 3D polyhedron and inside check.
 *
 * zPH3DClosest() finds the closest point from a point \a point on a 3D polyhedron \a ph. The result is
 * put into \a closestpoint. If \a point is inside of \a ph, \a point itself is the closest point.
 * zPH3DBoundaryClosest() finds the closest point from \a point on the boundary of \a ph, namely, on
 * the faces of \a ph, even if \a point is inside of \a ph. The result is put into \a closestpoint.
 * zPH3DSignedClosest() calculates the closest point from \a point on the boundary of \a ph, and puts
 * it into \a closestpoint, even if \a point is inside of \a ph. If there are multiple closest points, one of
 * them is chosen.
 * zPH3DDistFromPoint() computes the distance from \a point to \a ph.
 * zPH3DSignedDistFromPoint() computes the signed distance from \a point to \a ph, which is negative
 * if \a point is inside of \a ph.
 *
 * zPH3DPointIsInside() checks if a point \a point is inside of a 3D polyhedron \a ph. \a margin is a
 * margin of the inside area outward from the boundary of \a ph, namely, \a point is regarded to be
 * inside if the signed distance from the boundary, which is negative inside, is less than \a margin.
 * A negative \a margin shrinks the inside area.
 * \return
 * zPH3DClosest() and zPH3DDistFromPoint() return the distance from \a point to \a ph, which is zero
 * if \a point is inside of \a ph.
 * zPH3DBoundaryClosest() returns the distance from \a point to the boundary of \a ph. If \a ph has no
 * faces, it returns HUGE_VAL, and \a point itself is put into \a closestpoint.
 * zPH3DSignedClosest() and zPH3DSignedDistFromPoint() return the signed distance from \a point
 * to \a ph. They return HUGE_VAL if \a ph has no faces.
 * zPH3DPointIsInside() returns the true value if \a point is inside of \a ph. Otherwise, it returns
 * the false value.
 * \notes
 * \a ph can be non-convex, but has to be closed, namely, every edge is shared by two faces in the
 * opposite directions. A planar polyhedron that consists of triangles facing both sides of a plane is
 * also accepted, which has no inside area.
 */
__ZEO_EXPORT double zPH3DClosest(const zPH3D *ph, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zPH3DSignedClosest(const zPH3D *ph, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zPH3DBoundaryClosest(const zPH3D *ph, const zVec3D *point, zVec3D *closestpoint);
__ZEO_EXPORT double zPH3DDistFromPoint(const zPH3D *ph, const zVec3D *point);
__ZEO_EXPORT double zPH3DSignedDistFromPoint(const zPH3D *ph, const zVec3D *point);
__ZEO_EXPORT bool zPH3DPointIsInside(const zPH3D *ph, const zVec3D *point, double margin);

/*! \brief default ratio of the volume of a polyhedron to be filled with spheres */
#define ZEO_FILL_SPHERE_RATIO_DEFAULT ( 0.9 )
/*! \brief default tolerance of spheres to stick out of a polyhedron */
#define ZEO_FILL_SPHERE_TOL_DEFAULT   ( 0.05 )
/*! \brief maximum number of spheres to fill a polyhedron */
#define ZEO_FILL_SPHERE_NUM_MAX       100

/*! \brief fill a 3D polyhedron with spheres.
 *
 * zPH3DFillSphere() finds spheres that approximately fill a 3D polyhedron \a ph for collision checking.
 * The result is stored as a list of spheres pointed by \a list.
 * \a fillratio is the ratio of the volume of \a ph to be covered by the union of the spheres, which has to
 * be larger than 0 and not larger than 1. The volume is numerically measured, so that the actual ratio
 * might be less than \a fillratio by a few percent of the volume.
 * \a tol is the tolerance of depth by which spheres stick out of \a ph. It is a ratio to half of the longest
 * side of the axis-aligned bounding box of \a ph. If it is zero or negative, all spheres are inside of
 * \a ph, while many more spheres are required than those for a positive value.
 * The spheres are chosen one after another in order to newly fill the volume as much as possible with less
 * overlap. zListForEach() visits them in this order. The result is always the same for the same arguments.
 * The number of spheres is limited to ZEO_FILL_SPHERE_NUM_MAX. If the volume filled with them does not
 * reach \a fillratio, zPH3DFillSphere() warns it, and the spheres found so far are stored in \a list.
 * \a ph can be non-convex, but has to be closed (see zPH3DIsClosed()). Otherwise, zPH3DFillSphere() warns it,
 * and the spheres might stick out of \a ph beyond the tolerance or might not fill it. If faces of \a ph do not
 * share vertices, apply zPH3DMergeVert() in advance.
 *
 * zPH3DFillSphereDefault() does the same with zPH3DFillSphere() with ZEO_FILL_SPHERE_RATIO_DEFAULT and
 * ZEO_FILL_SPHERE_TOL_DEFAULT for \a fillratio and \a tol, respectively.
 * \return
 * zPH3DFillSphere() and zPH3DFillSphereDefault() return the number of spheres, which is always the size
 * of \a list. If \a fillratio is invalid, if \a ph does not have volume, or if they fail to allocate
 * memory, they return zero and make \a list empty.
 */
__ZEO_EXPORT int zPH3DFillSphere(const zPH3D *ph, double fillratio, double tol, zSphere3DList *list);
#define zPH3DFillSphereDefault(ph,list) \
  zPH3DFillSphere( ph, ZEO_FILL_SPHERE_RATIO_DEFAULT, ZEO_FILL_SPHERE_TOL_DEFAULT, list )

/*! \brief volume of a 3D polyhedron.
 *
 * zPH3DVolume() calculates the volume of a polyhedron \a ph.
 * \return
 * zPH3DVolume() returns the calculated volume.
 */
__ZEO_EXPORT double zPH3DVolume(const zPH3D *ph);

/*! \brief barycenter of a 3D polyhedron.
 *
 * zPH3DBarycenter() calculates the barycenter of a polyhedron \a ph.
 * The result is put into \a c.
 * \return
 * zPH3DBarycenter() returns a pointer to \a c.
 */
__ZEO_EXPORT zVec3D *zPH3DBarycenter(const zPH3D *ph, zVec3D *c);

/*! \brief inertia tensor of a 3D polyhedron.
 *
 * zPH3DInertia() calculates the inertial tensor of a polyhedron \a ph about the original point, given
 * its density by \a density.
 * zPH3DInertiaMass() calculates the inertia tensor of \a ph about the original point, given its mass
 * by \a mass instead of density.
 *
 * zPH3DBaryInertia() calculates the inertia tensor about barycenter of \a ph, given its density by
 * \a density.
 * zPH3DBaryInertiaMass() calculates the inertia tensor about barycenter of \a ph, given its mass by
 * \a mass instead of density.
 *
 * These four functions put the result into \a inertia.
 * \return
 * zPH3DInertia(), zPH3DInertiaMass(), zPH3DBaryInertia() and zPH3DBaryInertiaMass() return a pointer
 * \a inertia.
 */
__ZEO_EXPORT zMat3D *zPH3DInertia(const zPH3D *ph, double density, zMat3D *inertia);
__ZEO_EXPORT zMat3D *zPH3DInertiaMass(const zPH3D *ph, double mass, zMat3D *inertia);
__ZEO_EXPORT zMat3D *zPH3DBaryInertia(const zPH3D *ph, double density, zMat3D *inertia);
__ZEO_EXPORT zMat3D *zPH3DBaryInertiaMass(const zPH3D *ph, double mass, zMat3D *inertia);

/*! \brief axis-aligned bounding box of a 3D polyhedron.
 *
 * zPH3DAABB() computes the axis-aligned bounding box of vertices of a 3D polyhedron \a ph.
 * The result is put into \a aabb.
 * \return
 * zPH3DAABB() returns a pointer \a aabb. If \a ph has no vertices, it returns the null pointer,
 * and \a aabb is initialized.
 */
__ZEO_EXPORT zAABox3D *zPH3DAABB(const zPH3D *ph, zAABox3D *aabb);

/*! \brief check if a 3D polyhedron is closed.
 *
 * zPH3DIsClosed() checks if a 3D polyhedron \a ph is closed and consistently oriented, namely, if
 * the faces that share each edge run along it in the both directions in equal numbers. It accepts
 * an edge shared by more than two faces, e.g., an edge along which two solids touch each other.
 * Vertices are identified by their indices, so that two vertices at the same position are regarded
 * as different ones. Whether the faces are oriented outward or inward is not checked.
 * \return
 * zPH3DIsClosed() returns the true value if \a ph is closed. If \a ph has no face, if a face has
 * duplicate vertices, or if it fails to allocate internal memory, it returns the false value.
 */
__ZEO_EXPORT bool zPH3DIsClosed(const zPH3D *ph);

/*! \brief check if a 3D polyhedron is convex.
 *
 * zPH3DIsConvex() checks if a 3D polyhedron \a ph is convex within a tolerance relative to its size.
 * \a ph has to be closed (see zPH3DIsClosed()), have faces oriented outward, and not intersect
 * itself, which are not checked. A polyhedron that has an edge shared by more than two faces or
 * consists of more than one components is not convex.
 * \return
 * zPH3DIsConvex() returns the true value if \a ph is convex. If not, if \a ph has no face, if all faces
 * are degenerate, or if it fails to allocate internal memory, it returns the false value.
 */
__ZEO_EXPORT bool zPH3DIsConvex(const zPH3D *ph);

/* solid modeling */

/*! \brief create prism and pyramid by extrusion.
 *
 * zPH3DCreatePrism() creates a prism by extruding the bottom loop. The bottom face to be extruded forms
 * a loop of \a n vertices given by \a bottom.
 * \a shift is a shifting vector of the bottom for extrusion.
 * The result is put into \a prism.
 *
 * zPH3DCreatePyramid() creates a pyramid from the vertex \a vert and the bottom face to be extruded forms
 * a loop of \a n vertices given by \a bottom.
 * The result is put into \a pyr.
 * \notes
 * A non-convex shape is acceptable for the bottom to these functions, while crossing loops are not
 * acceptable.
 * \return
 * zPH3DCreatePrism() returns a pointer \a prism.
 * zPH3DCreatePyramid() returns a pointer \a pyr.
 */
__ZEO_EXPORT zPH3D *zPH3DCreatePrism(zPH3D *prism, const zVec3D bottom[], int n, const zVec3D *shift);
__ZEO_EXPORT zPH3D *zPH3DCreatePyramid(zPH3D *pyr, const zVec3D bottom[], int n, const zVec3D *vert);

/*! \brief create solid revolution.
 *
 * zPH3DCreateTorus() creates a torus which has a cross-section represented by a loop of \a n vertices
 * given by \a loop. The result is put into \a torus.
 *
 * zPH3DCreateLathe() creates a solid revolution which has a rim represented by \a rim with \a n vertices.
 * The result is put into \a lathe. It is different from zPH3DCreateTorus() at a point that \a rim does
 * not have to be a closed loop.
 *
 * For the both functions, the cross-section is revolved about the unit axis vector \a axis which passes
 * the point \a center. \a div is the number of division of rotation.
 * \return
 * zPH3DCreateTorus() returns a pointer \a torus.
 * zPH3DCreateLathe() returns a pointer \a lathe.
 * \notes
 * These functions do not check the validity of the shape of cross-sections.
 */
__ZEO_EXPORT zPH3D *zPH3DCreateTorus(zPH3D *torus, const zVec3D loop[], int n, int div, const zVec3D *center, const zVec3D *axis);
__ZEO_EXPORT zPH3D *zPH3DCreateLathe(zPH3D *lathe, const zVec3D rim[], int n, int div, const zVec3D *center, const zVec3D *axis);

/*! \brief flag to print status while reading polyhedral model from a file. */
__ZEO_EXPORT bool zeo_ph_echo_while_reading;
#define zPH3DEchoOn()  ( zeo_ph_echo_while_reading = true )
#define zPH3DEchoOff() ( zeo_ph_echo_while_reading = false )

/* ZTK */

#define ZTK_KEY_ZEO_PH_VERT    "vert"
#define ZTK_KEY_ZEO_PH_FACE    "face"
#define ZTK_KEY_ZEO_PH_LOOP    "loop"
#define ZTK_KEY_ZEO_PH_PRISM   "prism"
#define ZTK_KEY_ZEO_PH_PYRAMID "pyramid"

/*! \brief read a 3D polyhedron from a ZTK format processor. */
__ZEO_EXPORT zPH3D *zPH3DFromZTK(zPH3D *ph, ZTK *ztk);

__ZEO_EXPORT void zPH3DFPrintZTK(FILE *fp, const zPH3D *ph);

__END_DECLS

#ifdef __cplusplus
inline zPH3D::zPH3D(){ zPH3DInit( this ); }
inline zPH3D::~zPH3D(){ zPH3DDestroy( this ); }
inline int zPH3D::numVert() const { return zPH3DVertNum( this ); }
inline int zPH3D::numFace() const { return zPH3DFaceNum( this ); }
inline zVec3D *zPH3D::vert(int i){ return zPH3DVert( this, i ); }
inline const zVec3D *zPH3D::vert(int i) const { return zPH3DVert( this, i ); }
inline zTri3D *zPH3D::face(int i){ return zPH3DFace( this, i ); }
inline const zTri3D *zPH3D::face(int i) const { return zPH3DFace( this, i ); }
inline zVec3D *zPH3D::faceVert(int i, int j){ return zPH3DFaceVert( this, i, j ); }
inline const zVec3D *zPH3D::faceVert(int i, int j) const { return zPH3DFaceVert( this, i, j ); }
inline zVec3D *zPH3D::faceNorm(int i){ return zPH3DFaceNorm( this, i ); }
inline const zVec3D *zPH3D::faceNorm(int i) const { return zPH3DFaceNorm( this, i ); }
inline zPH3D *zPH3D::init(){ return zPH3DInit( this ); }
inline bool zPH3D::allocVert(int num){ zArrayFree( zPH3DVertArray(this) ); return zPH3DAllocVert( this, num ); }
inline bool zPH3D::allocFace(int num){ zArrayFree( zPH3DFaceArray(this) ); return zPH3DAllocFace( this, num ); }
inline zPH3D *zPH3D::alloc(int num_vert, int num_face){ zPH3D ph; return zPH3DAlloc( &ph, num_vert, num_face ) ? ph.moveto( *this ) : NULL; }
inline void zPH3D::destroy(){ zPH3DDestroy( this ); }
inline zPH3D *zPH3D::moveto(zPH3D &dest) noexcept {
  if( &dest == this ) return &dest;
  zPH3DDestroy( &dest );
  vert_array.moveto( dest.vert_array );
  face_array.moveto( dest.face_array );
  return &dest;
}
inline zPH3D *zPH3D::clone(zPH3D *dest) const {
  if( dest == this ) return dest;
  zPH3DDestroy( dest );
  return zPH3DClone( this, dest );
}
inline zPH3D *zPH3D::clone(zPH3D &dest) const { return clone( &dest ); }
inline zPH3D *zPH3D::mirror(zPH3D *dest, zAxis axis) const { zPH3D ph; return zPH3DMirror( this, &ph, axis ) ? ph.moveto( *dest ) : NULL; }
inline zPH3D *zPH3D::mirror(zPH3D &dest, zAxis axis) const { return mirror( &dest, axis ); }
inline zPH3D *zPH3D::scale(zPH3D *dest, double scale) const { zPH3D ph; return zPH3DScale( this, &ph, scale ) ? ph.moveto( *dest ) : NULL; }
inline zPH3D *zPH3D::scale(zPH3D &dest, double scale) const { return this->scale( &dest, scale ); }
inline zPH3D *zPH3D::scale(double scale){ return zPH3DScaleDRC( this, scale ); }
inline zPH3D *zPH3D::flip(zPH3D *dest) const { zPH3D ph; return zPH3DFlip( this, &ph ) ? ph.moveto( *dest ) : NULL; }
inline zPH3D *zPH3D::flip(zPH3D &dest) const { return flip( &dest ); }
inline zPH3D *zPH3D::flip(){ return zPH3DFlipDRC( this ); }
inline zPH3D *zPH3D::mergeVert(zPH3D *dest, double tol = zTOL) const { zPH3D ph; return zPH3DMergeVert( this, &ph, tol ) ? ph.moveto( *dest ) : NULL; }
inline zPH3D *zPH3D::mergeVert(zPH3D &dest, double tol = zTOL) const { return mergeVert( &dest, tol ); }
inline zPH3D *zPH3D::mergeVert(double tol = zTOL){ return zPH3DMergeVertDRC( this, tol ); }
inline zPH3D *zPH3D::xform(const zFrame3D *frame, zPH3D *dest) const { return zPH3DXform( this, frame, dest ); }
inline zPH3D *zPH3D::xform(const zFrame3D &frame, zPH3D &dest) const { return zPH3DXform( this, &frame, &dest ); }
inline zPH3D *zPH3D::xformInv(const zFrame3D *frame, zPH3D *dest) const { return zPH3DXformInv( this, frame, dest ); }
inline zPH3D *zPH3D::xformInv(const zFrame3D &frame, zPH3D &dest) const { return zPH3DXformInv( this, &frame, &dest ); }
inline const zVec3D *zPH3D::contigVert(const zVec3D *point, double *distance = NULL) const { return zPH3DContigVert( this, point, distance ); }
inline const zVec3D *zPH3D::contigVert(const zVec3D &point, double *distance = NULL) const { return zPH3DContigVert( this, &point, distance ); }
inline double zPH3D::closest(const zVec3D *point, zVec3D *closestpoint) const { return zPH3DClosest( this, point, closestpoint ); }
inline double zPH3D::closest(const zVec3D &point, zVec3D *closestpoint) const { return zPH3DClosest( this, &point, closestpoint ); }
inline double zPH3D::signedClosest(const zVec3D *point, zVec3D *closestpoint) const { return zPH3DSignedClosest( this, point, closestpoint ); }
inline double zPH3D::signedClosest(const zVec3D &point, zVec3D *closestpoint) const { return zPH3DSignedClosest( this, &point, closestpoint ); }
inline double zPH3D::boundaryClosest(const zVec3D *point, zVec3D *closestpoint) const { return zPH3DBoundaryClosest( this, point, closestpoint ); }
inline double zPH3D::boundaryClosest(const zVec3D &point, zVec3D *closestpoint) const { return zPH3DBoundaryClosest( this, &point, closestpoint ); }
inline double zPH3D::distanceFromPoint(const zVec3D *point) const { return zPH3DDistFromPoint( this, point ); }
inline double zPH3D::distanceFromPoint(const zVec3D &point) const { return zPH3DDistFromPoint( this, &point ); }
inline double zPH3D::signedDistanceFromPoint(const zVec3D *point) const { return zPH3DSignedDistFromPoint( this, point ); }
inline double zPH3D::signedDistanceFromPoint(const zVec3D &point) const { return zPH3DSignedDistFromPoint( this, &point ); }
inline bool zPH3D::pointIsInside(const zVec3D *point, double margin = zTOL) const { return zPH3DPointIsInside( this, point, margin ); }
inline bool zPH3D::pointIsInside(const zVec3D &point, double margin = zTOL) const { return zPH3DPointIsInside( this, &point, margin ); }
inline int zPH3D::fillSphere(zSphere3DList *list, double fillratio = ZEO_FILL_SPHERE_RATIO_DEFAULT, double tol = ZEO_FILL_SPHERE_TOL_DEFAULT) const { list->destroy(); return zPH3DFillSphere( this, fillratio, tol, list ); }
inline int zPH3D::fillSphere(zSphere3DList &list, double fillratio = ZEO_FILL_SPHERE_RATIO_DEFAULT, double tol = ZEO_FILL_SPHERE_TOL_DEFAULT) const { return fillSphere( &list, fillratio, tol ); }
inline double zPH3D::volume() const { return zPH3DVolume( this ); }
inline zVec3D *zPH3D::barycenter(zVec3D *center) const { return zPH3DBarycenter( this, center ); }
inline zVec3D zPH3D::barycenter() const { zVec3D center; zPH3DBarycenter( this, &center ); return center; }
inline zMat3D *zPH3D::inertia(double density, zMat3D *_inertia) const { return zPH3DInertia( this, density, _inertia ); }
inline zMat3D zPH3D::inertia(double density) const { zMat3D _inertia; zPH3DInertia( this, density, &_inertia ); return _inertia; }
inline zMat3D *zPH3D::inertiaMass(double mass, zMat3D *_inertia) const { return zPH3DInertiaMass( this, mass, _inertia ); }
inline zMat3D zPH3D::inertiaMass(double mass) const { zMat3D _inertia; zPH3DInertiaMass( this, mass, &_inertia ); return _inertia; }
inline zMat3D *zPH3D::baryInertia(double density, zMat3D *_inertia) const { return zPH3DBaryInertia( this, density, _inertia ); }
inline zMat3D zPH3D::baryInertia(double density) const { zMat3D _inertia; zPH3DBaryInertia( this, density, &_inertia ); return _inertia; }
inline zMat3D *zPH3D::baryInertiaMass(double mass, zMat3D *_inertia) const { return zPH3DBaryInertiaMass( this, mass, _inertia ); }
inline zMat3D zPH3D::baryInertiaMass(double mass) const { zMat3D _inertia; zPH3DBaryInertiaMass( this, mass, &_inertia ); return _inertia; }
inline zAABox3D *zPH3D::aabb(zAABox3D *box) const { return zPH3DAABB( this, box ); }
inline zAABox3D zPH3D::aabb() const { zAABox3D box; zPH3DAABB( this, &box ); return box; }
inline bool zPH3D::isClosed() const { return zPH3DIsClosed( this ); }
inline bool zPH3D::isConvex() const { return zPH3DIsConvex( this ); }
inline zPH3D *zPH3D::createPrism(const zVec3D bottom[], int n, const zVec3D *shift){ zPH3D ph; return zPH3DCreatePrism( &ph, bottom, n, shift ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::createPrism(const zVec3D bottom[], int n, const zVec3D &shift){ zPH3D ph; return zPH3DCreatePrism( &ph, bottom, n, &shift ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::createPyramid(const zVec3D bottom[], int n, const zVec3D *vert){ zPH3D ph; return zPH3DCreatePyramid( &ph, bottom, n, vert ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::createPyramid(const zVec3D bottom[], int n, const zVec3D &vert){ zPH3D ph; return zPH3DCreatePyramid( &ph, bottom, n, &vert ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::createTorus(const zVec3D loop[], int n, int div, const zVec3D *center, const zVec3D *axis){ zPH3D ph; return zPH3DCreateTorus( &ph, loop, n, div, center, axis ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::createTorus(const zVec3D loop[], int n, int div, const zVec3D &center, const zVec3D &axis){ zPH3D ph; return zPH3DCreateTorus( &ph, loop, n, div, &center, &axis ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::createLathe(const zVec3D rim[], int n, int div, const zVec3D *center, const zVec3D *axis){ zPH3D ph; return zPH3DCreateLathe( &ph, rim, n, div, center, axis ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::createLathe(const zVec3D rim[], int n, int div, const zVec3D &center, const zVec3D &axis){ zPH3D ph; return zPH3DCreateLathe( &ph, rim, n, div, &center, &axis ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::fromZTK(ZTK *ztk){ zPH3D ph; return zPH3DFromZTK( &ph, ztk ) ? ph.moveto( *this ) : NULL; }
inline void zPH3D::fprintZTK(FILE *fp) const { zPH3DFPrintZTK( fp, this ); }
#endif

#include <zeo/zeo_ph3d_list.h>
#include <zeo/zeo_ph3d_stl.h>
#include <zeo/zeo_ph3d_ply.h>
#include <zeo/zeo_ph3d_obj.h>

#ifdef __ZEO_USE_DAE
#include <zeo/zeo_ph3d_dae.h>
#endif /* __ZEO_USE_DAE */

#ifdef __cplusplus
inline zPH3D *zPH3D::readSTL(const char *filename){ zPH3D ph; char name[BUFSIZ]; return zPH3DReadFileSTL( &ph, filename, name, BUFSIZ ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::readPLY(const char *filename){ zPH3D ph; return zPH3DReadFilePLY( &ph, filename ) ? ph.moveto( *this ) : NULL; }
inline zPH3D *zPH3D::readOBJ(const char *filename){ zPH3D ph; return zPH3DReadFileOBJ( &ph, filename ) ? ph.moveto( *this ) : NULL; }
#ifdef __ZEO_USE_DAE
inline zPH3D *zPH3D::readDAE(const char *filename){ zPH3D ph; return zPH3DReadFileDAE( &ph, filename ) ? ph.moveto( *this ) : NULL; }
#endif /* __ZEO_USE_DAE */
inline void zPH3D::writeSTL(const char *filename, const char *shapename) const { zPH3DWriteFileSTL( this, filename, shapename ); }
inline bool zPH3D::writePLY(const char *filename) const { return zPH3DWriteFilePLY_ASCII( this, filename ); }
inline bool zPH3D::writePLYBin(const char *filename) const { return zPH3DWriteFilePLY_Bin( this, filename ); }
#endif /* __cplusplus */

#endif /* __ZEO_PH3D_H__ */
