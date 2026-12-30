/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_errmsg - error messages.
 */

#ifndef __ZEO_ERRMSG_H__
#define __ZEO_ERRMSG_H__

/* NOTE: never include this header file in user programs. */

/* error messages */

#define ZEO_ERR_NULLPOINTERASSIGNED           "null pointer assigned for %s"

#define ZEO_ERR_ZERODIV                       "cannot divide by zero value"
#define ZEO_ERR_VEC_ZERONORM                  "cannot normalize a vector whose norm is zero or not greater than the tolerance"
#define ZEO_ERR_MAT_SINGULAR                  "matrix is singular"
#define ZEO_ERR_MAT_NOTSO3                    "matrix is not orthonormal"

#define ZEO_ERR_INVALID_AXIS                  "invalid axis identifier : %d"
#define ZEO_ERR_INVALID_AXIS_NAME             "invalid axis name : %s"
#define ZEO_ERR_INVALID_DIR                   "invalid direction identifier : %d"
#define ZEO_ERR_INVALID_DIR_NAME              "invalid direction name : %s"

#define ZEO_ERR_IDENT_AXIS                    "identical axis %d"
#define ZEO_ERR_ZERO_AXIS                     "axis %d is zero"
#define ZEO_ERR_PARALLEL_AXIS                 "axis %d is zero or parallel to axis %d"

#define ZEO_ERR_INVALID_RGBSTR                "invalid size of RGB specification, strlen(%s)=%d"

#define ZEO_ERR_TEXTURE_INVALID_COORD_ID      "%d: invalid identifier of a coordinate specified."

#define ZEO_ERR_INVALID_INDEX                 "invalid index specified"

#define ZEO_ERR_ELEM_DEG_PLANE                "too small normal vector to define a plane"
#define ZEO_ERR_ELEM_DEG_TRI                  "triangle degenerated"
#define ZEO_ERR_ELEM_DEG_BOX                  "box degenerated"

#define ZEO_ERR_ELEM_NPTR_SPECIFIED(XD)       "null pointer specified for position / direction vector of a " #XD " line"
#define ZEO_ERR_ELEM_ZERO_DIRVEC(XD)          "cannot create a " #XD " line from a zero direction vector"

#define ZEO_ERR_NOVERT                        "polyhedron has no vertices"
#define ZEO_ERR_NOFACE                        "polyhedron has no face"
#define ZEO_ERR_TOOMANY_CENTERS               "too many center points"
#define ZEO_ERR_TOOMANY_RADII                 "too many radii"

#define ZEO_ERR_PH_INVALID_VERT_ID            "%d: invalid identifier of a vertex specified."
#define ZEO_ERR_PH_INVALID_FACE               "found %d invalid face keys"
#define ZEO_ERR_PH_INVALID_LOOP               "invalid format for loop"
#define ZEO_ERR_PH_EMPTY                      "polyhedron without faces"
#define ZEO_ERR_PH_NOTCONNECTED               "faces of a polyhedron not connected with each other"
#define ZEO_ERR_PH_SELFINTERSECT              "polyhedron intersecting itself"
#define ZEO_ERR_PH_TOOSMALL_ARC               "too small radius of an arc: %g"
#define ZEO_ERR_PH_INVALID_FILLRATIO          "invalid ratio to fill a shape: %g"
#define ZEO_ERR_PH_NOVOLUME                   "shape without volume to be filled"

#define ZEO_ERR_TOOLONGNAME                   "too long name, truncated to %s"

#define ZEO_ERR_TOOMANY_OPTICALINFO           "too many optical-infos specified"
#define ZEO_ERR_INVALID_OPTICALINFO           "invalid description for optical-info"
#define ZEO_ERR_UNNAMED_OPTICALINFO           "unnamed optical-info exists"

#define ZEO_ERR_PCD_INVALID_VERSION           "invalid string for version: %s"
#define ZEO_ERR_PCD_MISMATCH_NUMOFFIELDS      "mismatch number of fields: %d"
#define ZEO_ERR_PCD_INVALID_FIELDSIZE         "invalid field size: %d"
#define ZEO_ERR_PCD_UNKNOWN_FIELDTYPE         "unknown field type identifier: %s"
#define ZEO_ERR_PCD_UNKNOWN_VALUETYPE         "unknown value type: %s"
#define ZEO_ERR_PCD_INVALID_COUNT             "can only handle 3D point cloud"
#define ZEO_ERR_PCD_UNSPEC_WIDTH              "width not specified"
#define ZEO_ERR_PCD_UNSPEC_HEIGHT             "height not specified"
#define ZEO_ERR_PCD_INVALID_VIEWPOINT         "invalid specification of viewpoint"
#define ZEO_ERR_PCD_UNSPEC_NUMOFPOINTS        "number of points not specified"
#define ZEO_ERR_PCD_INVALID_NUMOFPOINTS       "inconsistent number of points: %d VS %d x %d"
#define ZEO_ERR_PCD_UNSPEC_DATATYPE           "data type not specified"
#define ZEO_ERR_PCD_UNKNOWN_DATATYPE          "unknown data type identifier: %s"
#define ZEO_ERR_PCD_UNKNOWN_KEY               "unknown key in PCD header: %s"
#define ZEO_ERR_PCD_INVALID_HEADER            "invalid PCD file header"
#define ZEO_ERR_PCD_INVALID_DATATYPE          "invalid data type"
#define ZEO_ERR_PCD_INVALID_FORMAT            "unknown point cloud format: %s"
#define ZEO_ERR_PCD_FAILED_TO_READ_DATA       "failed to read compressed data (%u/%u byte)"
#define ZEO_ERR_PCD_FAILED_TO_DECOMPRESS      "failed to decompress data (%u/%u byte)"

#define ZEO_ERR_VEC3DDATA_SIZEMISMATCH        "size mismatch between two sets of 3D points %d / %d"
#define ZEO_ERR_VEC3DDATA_IDENTFRAME_TOOFEWPOINTS "too few points to identify the transformation: %d"
#define ZEO_ERR_VEC3DDATA_IDENTFRAME_DEGENERATE "points are collinear or coincident to identify the transformation"

#define ZEO_ERR_STL_UNREADABLE                "unreadable file. probably not a STL file."
#define ZEO_ERR_STL_INCOMPLETE                "incomplete STL file"

#define ZEO_ERR_PLY_UNREADABLE                "unreadable file. probably not a PLY file"
#define ZEO_ERR_PLY_INCOMPLETE                "incomplete PLY file"
#define ZEO_ERR_PLY_INV_FORMAT                "invalid format %s"
#define ZEO_ERR_PLY_TOOMANYELEM               "too many definitions of elements"
#define ZEO_ERR_PLY_TOOMANYPRP                "too many definitions of properties"
#define ZEO_ERR_PLY_UNKNOWNELEM               "unknown element: %s"
#define ZEO_ERR_PLY_UNKNOWNPRP                "unknown property: %s"
#define ZEO_ERR_PLY_UNSUPPORTED               "unsupported description"

#define ZEO_ERR_DAE_UNSUPPORTED               "DAE file not supported"
#define ZEO_ERR_DAE_ACCESSOR_UNASSIGNED       "accessor unassigned to source %s"
#define ZEO_ERR_DAE_SIZEMISMATCH_ARRAY        "size mismatch between arrays %d / %d"      
#define ZEO_ERR_DAE_STRIDEMISMATCH            "inconsistent stride %d/%d"
#define ZEO_ERR_DAE_EMPTY_URI                 "empty URI specified"
#define ZEO_ERR_DAE_INVALID_URI               "invalid URI: %s"
#define ZEO_ERR_DAE_UNKNOWN_SRC               "unknown source %s"
#define ZEO_ERR_DAE_INVALID_SRC               "invalid type of source"
#define ZEO_ERR_DAE_VERT_UNASSIGNED           "vertices unassigned"
#define ZEO_ERR_DAE_IDENTMISMATCH             "identifiers mismatch %s / %s"
#define ZEO_ERR_DAE_EMPTYNODE                 "empty node specified"
#define ZEO_ERR_DAE_SCENE_UNDEF               "visual_scene undefined"
#define ZEO_ERR_DAE_NOTCOLLADA                "This is not a COLLADA file"
#define ZEO_ERR_DAE_NOGEOMETRY                "no geometries contained"
#define ZEO_ERR_DAE_UNSUPPORTED_PRIM          "non-triangle face, not supported"
#define ZEO_ERR_DAE_INVALID_PRIM              "invalid DAE file %s"
#define ZEO_ERR_DAE_FAILURE                   "failed to create a polyhedron from a DAE file %s"

#define ZEO_ERR_NURBS_EMPTY                   "empty NURBS"
#define ZEO_ERR_NURBS_INVALID_ORDER           "invalid order for NURBS"
#define ZEO_ERR_NURBS_INVALID_WEIGHT          "weights of control points of NURBS too small"
#define ZEO_ERR_NURBS_SIZEMISMATCH            "size mismatch between control points of two NURBS surfaces"
#define ZEO_ERR_NURBS_KNOTALREADY             "knot already allocated"
#define ZEO_ERR_NURBS_CPALREADY               "control point already allocated"
#define ZEO_ERR_NURBS_INVALID_CP              "invalid index of control point specified"
#define ZEO_ERR_NURBS_FIT_SIZEMISMATCH        "size mismatch between points and parameters to fit NURBS to"
#define ZEO_ERR_NURBS_FIT_NOPARAM             "parameters of points required to fit a NURBS surface"
#define ZEO_ERR_NURBS_FIT_UNCLAMPED           "cannot fix control points of NURBS due to unclamped knots"
#define ZEO_ERR_NURBS_FIT_NOCORNER            "no point found at a corner of NURBS"
#define ZEO_ERR_NURBS_FIT_NOTSURFACE          "NURBS curve specified, though a surface is required"
#define ZEO_ERR_NURBS_FIT_FLAT                "cannot fit a closed NURBS surface to points on a plane"
#define ZEO_ERR_NURBS_FIT_CLOSED_KNOT         "cannot optimize knots of NURBS to be smoothly closed"

#define ZEO_ERR_SHAPE_INVALID_TYPE            "invalid shape type assigned."
#define ZEO_ERR_SHAPE_EMPTY                   "empty shape specified"
#define ZEO_ERR_SHAPE_TYPEMISMATCH            "mismatch type of shapes: %s and %s"
#define ZEO_ERR_SHAPE_SIZEMISMATCH            "mismatch number of vertices of polyhedra: %d and %d"
#define ZEO_ERR_SHAPE_ZEROC                   "zero-distance centers specified"
#define ZEO_ERR_SHAPE_UNNAME                  "unnamed shape exists"
#define ZEO_ERR_SHAPE_UNDEF                   "undefined shape %s referred"
#define ZEO_ERR_SHAPE_INVALID_MIRRORAXIS      "cannot mirror about axis: %s"

#define ZEO_ERR_MULTISHAPE_UNNAMED_OPTIC      "cannot add an unnamed optical info set"
#define ZEO_ERR_MULTISHAPE_DUP_OPTIC          "%s: a different optical info set with the same name already exists"
#define ZEO_ERR_MULTISHAPE_UNNAMED_TEXTURE    "cannot add an unnamed texture"
#define ZEO_ERR_MULTISHAPE_DUP_TEXTURE        "%s: a texture with the same name already exists"
#define ZEO_ERR_MULTISHAPE_SELFMERGE          "cannot merge multiple shapes to itself"
#define ZEO_ERR_MULTISHAPE_UNNAMED_SHAPE      "cannot add an unnamed shape"
#define ZEO_ERR_MULTISHAPE_DUP_SHAPE          "%s: a shape with the same name already exists"

#define ZEO_ERR_EMPTYSET                      "empty set assigned"

#define ZEO_ERR_CH_DEG1                       "point set degenerated into a single point"
#define ZEO_ERR_CH_DEG2                       "point set degenerated onto a single line"
#define ZEO_ERR_CH_DEG3                       "point set degenerated onto a single plane"

#define ZEO_ERR_BREP_CONV                     "cannot convert polyhedron to B-Rep solid"

#define ZEO_ERR_CC3D_INCONSISTENT             "inconsistent topology of a cell complex"
#define ZEO_ERR_CC3D_OPENPH                   "polyhedron not closed"
#define ZEO_ERR_CC3D_INVERTEDPH               "polyhedron with faces oriented inward"

#define ZEO_ERR_VORONOI_CONV                  "cannot convert Delaunay triangles to Voronoi cells"

#define ZEO_ERR_COLCHK_LINE_PARALLEL          "lines are parallel"
#define ZEO_ERR_COLCHK_PLANE_IDENT            "planes are identical"
#define ZEO_ERR_COLCHK_PLANE_PARALLEL         "planes are parallel"

#define ZEO_ERR_OCTREE_POINT_OUTOFREGION      "point out of region"

#define ZEO_ERR_TERRA_INVALIDGRIDSIZE         "grid size unspecified"
#define ZEO_ERR_TERRA_INVALIDRESOLUTION       "too fine (or negative) grid resolution"
#define ZEO_ERR_TERRA_OUTOFREGION             "out of region (%g,%g): cannot estimate ground height"
#define ZEO_ERR_TERRA_OUTOFRANGE              "grid out of range"

#define ZEO_ERR_MAP_TYPENOTSPECIFIED          "map type unspecified."

#define ZEO_ERR_FATAL                         "fatal error! - please report to the author"

/* warning messages */

#define ZEO_WARN_TEXTURE_COORD_UNMATCH             "%d: unmatched identifier of a coordinate"
#define ZEO_WARN_TEXTURE_UNKNOWN_TYPE              "unknown texture type: %s"
#define ZEO_WARN_TEXTURE_EMPTY                     "empty set of coordinates assigned for a texture."
#define ZEO_WARN_TEXTURE_READFUNCTION_NOT_ASSIGNED "function to read texture not assigned"

#define ZEO_WARN_LINE3D_NOT_UNIQUE_COMMONPERP      "cannot find a unique common parpendicular of parallel 3D lines, choose a nominal one"

#define ZEO_WARN_AABOX3D_NEGATIVE_MAGNITUDE        "negative magnitude assigned for expansion, reversed"

#define ZEO_WARN_SHAPE_ECYL_PARALLEL_REF           "reference vector parallel to the axis of an elliptic cylinder, radial vectors automatically defined"

#define ZEO_WARN_PCD_LACKOFDATA                    "short of data"

#define ZEO_WARN_PH_VERT_UNMATCH                   "%d: unmatched identifier of a vertex"
#define ZEO_WARN_PH_DUPDEF                         "duplicate definition of polyhedron, ignored"
#define ZEO_WARN_PH_NOTCLOSED                      "polyhedron not closed, the result might be inaccurate"
#define ZEO_WARN_PH_FILLRATIO                      "polyhedron filled with %d spheres by ratio %g less than %g"

#define ZEO_WARN_STL_MISSINGLOOP                   "missing the initiator of outer loop"
#define ZEO_WARN_STL_MISSINGDATA                   "missing data in STL"
#define ZEO_WARN_STL_TOOMANYVERT                   "too many vertices in an outer loop"
#define ZEO_WARN_STL_TOOFEWVERT                    "too few vertices in an outer loop"
#define ZEO_WARN_STL_INVALIDFACET                  "invalid facet ignored"

#define ZEO_WARN_SHAPE_DUP                         "%s: name of a shape duplicated."
#define ZEO_WARN_SHAPE_INVALID_BB                  "bounding-box not generated because it is only for polyhedra."
#define ZEO_WARN_SHAPE_UNKNOWNOPTIC                "%s: unknown name of optical info set."
#define ZEO_WARN_SHAPE_UNKNOWNTEXTURE              "%s: unknown name of a texture data."
#define ZEO_WARN_SHAPE_OVRRDN_PH                   "shape type overridden by polyhedron"
#define ZEO_WARN_SHAPE_UNKNOWNFORMAT               "%s: unknown format of a shape."
#define ZEO_WARN_SHAPE_INVALID_MIRRORTYPE          "cannot specify type for mirrored shape : %s. destroyed"

#define ZEO_WARN_MULTISHAPE_EMPTY                  "empty shapes assigned."
#define ZEO_WARN_MULTISHAPE_EMPTY_OCTREE           "empty octree assigned."

#define ZEO_WARN_MAPNET_EMPTY                      "empty map net assigned."

#define ZEO_WARN_VEC3DDATA_NORMAL_TOOFEWPOINTS     "too few points to identify the normal vector"
#define ZEO_WARN_VEC3DDATA_NORMAL_TOOMANYPOINTS    "too many points to identify the normal vector"

#endif /* __ZEO_ERRMSG_H__ */
