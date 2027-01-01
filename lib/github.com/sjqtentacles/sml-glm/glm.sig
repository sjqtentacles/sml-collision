(* glm.sig

   Pure linear algebra and transforms for graphics, in the spirit of GLM/GLSL.

   Conventions:
   - Matrices are stored column-major, matching OpenGL's memory layout, and
     transforms follow the right-handed coordinate system. Angles are in
     radians; use `radians`/`degrees` to convert.
   - `Mat*.mulV` applies a matrix to a (column) vector: result = M * v.
   - `inverse` returns NONE for singular matrices, including those whose
     computed determinant is non-zero only through rounding.
   - `normalize` of a zero-length vector returns the zero vector (it never
     divides by zero).
   - Functions that cannot answer return a sentinel (`Vec3.zero`, the zero
     vector, `Quat.id`) under their original names and NONE under the `...Opt`
     names beside them, which is the form to use when a caller must tell a
     failure from a real answer. Every function that returns a vector,
     quaternion or matrix `option` except the `inverse` of `Mat2`/`Mat3`/`Mat4`
     and `fromListOpt`/`fromList` (which only count elements) returns NONE
     rather than a value with a NaN or infinite component, whichever input
     caused it.
   - `min`, `max`, `clamp`, `floor`, `fract`, `step`, `smoothstep`, `reflect`,
     `refract` and `faceforward` are the GLSL 4.60 functions of those names
     (specification sections 8.3 and 8.5). `min (x, y)` is `y < x ? y : x`
     and `max (x, y)` is `x < y ? y : x` as written there, so of 0.0 and ~0.0,
     or when either is NaN, the component of the first argument is returned
     (`Real.min`/`Real.max` ignore a NaN and differ between compilers on the
     zeros). `fract` differs from GLSL in one case, noted at its declaration.

   All operations are pure, and total with these exceptions: `fromList` on
   `Mat2`/`Mat3`/`Mat4` raises `Fail` for a list of the wrong length (use
   `fromListOpt`), and `get`/`row`/`col` raise `Subscript` for an index outside
   the matrix. Arithmetic is over `real`. *)

signature GLM =
sig
  val pi : real
  val radians : real -> real            (* degrees -> radians *)
  val degrees : real -> real            (* radians -> degrees *)
  val clamp   : real * real * real -> real   (* clamp (x, lo, hi) *)
  val lerp    : real * real * real -> real   (* lerp (a, b, t) *)
  (* x - floor x, in [0, 1). For a negative x so small that the subtraction
     rounds to 1.0 (x = ~1E~20, say) the result is the largest real below 1,
     where GLSL gives 1.0. NaN for NaN and for infinite x. *)
  val fract   : real -> real
  val sign    : real -> real                 (* ~1, 0 or 1; 0 for NaN *)
  val step    : real * real -> real          (* step (edge, x): 0 if x < edge, else 1 *)
  (* smoothstep (edge0, edge1, x): 0 below edge0, 1 above edge1 and the Hermite
     curve 3t^2 - 2t^3 of t = (x - edge0) / (edge1 - edge0) between. The cases
     GLSL leaves undefined are defined here: with edge0 = edge1 it is
     `step (edge0, x)`; with edge0 > edge1 the same formula gives the falling
     curve, 1 - smoothstep (edge1, edge0, x). Infinite edges give the limit: 0
     at or below the lower edge, 1 at or above the upper one, and for x strictly
     between them 1 if only the lower edge is infinite, 0 if only the upper one
     is, 1/2 if both are (all mirrored when the edges are reversed). Finite
     edges whose difference overflows are handled without overflow. NaN only
     if an argument is NaN. *)
  val smoothstep : real * real * real -> real

  structure Vec2 :
  sig
    type t
    val v : real * real -> t
    val x : t -> real
    val y : t -> real
    val zero : t
    val toList : t -> real list

    val add   : t * t -> t
    val sub   : t * t -> t
    val mulc  : t * t -> t            (* componentwise (Hadamard) product *)
    val scale : real * t -> t
    val neg   : t -> t

    val dot      : t * t -> real
    val length   : t -> real
    val lengthSq : t -> real
    val dist     : t * t -> real
    val normalize : t -> t
    val lerp : t * t * real -> t

    (* --- constants and conversions --- *)
    val one : t
    val unitX : t
    val unitY : t
    val fromList : real list -> t option     (* NONE unless 2 elements *)
    val toTuple  : t -> real * real

    (* NONE for the zero vector and for NaN or infinite components. *)
    val normalizeOpt : t -> t option

    (* --- GLSL 4.60 section 8.3, componentwise --- *)
    val map   : (real -> real) -> t -> t
    val min   : t * t -> t
    val max   : t * t -> t
    val abs   : t -> t
    val floor : t -> t
    val ceil  : t -> t
    val fract : t -> t
    val sign  : t -> t
    val clamp : t * t * t -> t               (* clamp (x, lo, hi) *)

    (* --- GLSL 4.60 section 8.5 --- *)
    (* reflect (I, N) = I - 2 (N.I) N, for a unit normal N *)
    val reflect : t * t -> t
    (* refract (I, N, eta) for unit I and N and ratio of indices eta; the zero
       vector on total internal reflection *)
    val refract : t * t * real -> t
    (* faceforward (N, I, Nref) = N if Nref.I < 0, otherwise ~N *)
    val faceforward : t * t * t -> t
    (* Angle between two vectors of any length, in [0, pi]; 0 if either is
       zero. *)
    val angle : t * t -> real
    (* projectOnto (a, b): the component of a along b; zero if b is zero. *)
    val projectOnto : t * t -> t

    val perp   : t -> t                (* a quarter turn counter-clockwise *)
    val cross  : t * t -> real         (* z of the 3D cross product *)
    val rotate : real * t -> t         (* angle (radians), counter-clockwise *)

    val equal  : t * t -> bool
    val approx : real -> t * t -> bool
    val toString : t -> string
  end

  structure Vec3 :
  sig
    type t
    val v : real * real * real -> t
    val x : t -> real
    val y : t -> real
    val z : t -> real
    val zero : t
    val toList : t -> real list

    val add   : t * t -> t
    val sub   : t * t -> t
    val mulc  : t * t -> t
    val scale : real * t -> t
    val neg   : t -> t

    val dot      : t * t -> real
    val cross    : t * t -> t
    val length   : t -> real
    val lengthSq : t -> real
    val dist     : t * t -> real
    val normalize : t -> t
    val lerp : t * t * real -> t

    (* --- constants and conversions --- *)
    val one : t
    val unitX : t
    val unitY : t
    val unitZ : t
    val fromList : real list -> t option     (* NONE unless 3 elements *)
    val toTuple  : t -> real * real * real
    val fromVec2 : Vec2.t * real -> t
    val xy : t -> Vec2.t

    (* NONE for the zero vector and for NaN or infinite components. *)
    val normalizeOpt : t -> t option

    (* --- GLSL 4.60 section 8.3, componentwise --- *)
    val map   : (real -> real) -> t -> t
    val min   : t * t -> t
    val max   : t * t -> t
    val abs   : t -> t
    val floor : t -> t
    val ceil  : t -> t
    val fract : t -> t
    val sign  : t -> t
    val clamp : t * t * t -> t               (* clamp (x, lo, hi) *)

    (* --- GLSL 4.60 section 8.5 --- *)
    (* reflect (I, N) = I - 2 (N.I) N, for a unit normal N *)
    val reflect : t * t -> t
    (* refract (I, N, eta) for unit I and N and ratio of indices eta; the zero
       vector on total internal reflection *)
    val refract : t * t * real -> t
    (* faceforward (N, I, Nref) = N if Nref.I < 0, otherwise ~N *)
    val faceforward : t * t * t -> t
    (* Angle between two vectors of any length, in [0, pi]; 0 if either is
       zero. *)
    val angle : t * t -> real
    (* projectOnto (a, b): the component of a along b; zero if b is zero. *)
    val projectOnto : t * t -> t

    val equal  : t * t -> bool
    val approx : real -> t * t -> bool
    val toString : t -> string
  end

  structure Vec4 :
  sig
    type t
    val v : real * real * real * real -> t
    val x : t -> real
    val y : t -> real
    val z : t -> real
    val w : t -> real
    val zero : t
    val toList : t -> real list

    val add   : t * t -> t
    val sub   : t * t -> t
    val mulc  : t * t -> t
    val scale : real * t -> t
    val neg   : t -> t

    val dot      : t * t -> real
    val length   : t -> real
    val lengthSq : t -> real
    val dist     : t * t -> real
    val normalize : t -> t
    val lerp : t * t * real -> t

    (* --- constants and conversions --- *)
    val one : t
    val unitX : t
    val unitY : t
    val unitZ : t
    val unitW : t
    val fromList : real list -> t option     (* NONE unless 4 elements *)
    val toTuple  : t -> real * real * real * real
    val fromVec3 : Vec3.t * real -> t
    val xyz : t -> Vec3.t

    (* NONE for the zero vector and for NaN or infinite components. *)
    val normalizeOpt : t -> t option

    (* --- GLSL 4.60 section 8.3, componentwise --- *)
    val map   : (real -> real) -> t -> t
    val min   : t * t -> t
    val max   : t * t -> t
    val abs   : t -> t
    val floor : t -> t
    val ceil  : t -> t
    val fract : t -> t
    val sign  : t -> t
    val clamp : t * t * t -> t               (* clamp (x, lo, hi) *)

    (* --- GLSL 4.60 section 8.5 --- *)
    (* reflect (I, N) = I - 2 (N.I) N, for a unit normal N *)
    val reflect : t * t -> t
    (* refract (I, N, eta) for unit I and N and ratio of indices eta; the zero
       vector on total internal reflection *)
    val refract : t * t * real -> t
    (* faceforward (N, I, Nref) = N if Nref.I < 0, otherwise ~N *)
    val faceforward : t * t * t -> t
    (* Angle between two vectors of any length, in [0, pi]; 0 if either is
       zero. *)
    val angle : t * t -> real
    (* projectOnto (a, b): the component of a along b; zero if b is zero. *)
    val projectOnto : t * t -> t

    val equal  : t * t -> bool
    val approx : real -> t * t -> bool
    val toString : t -> string
  end

  structure Mat2 :
  sig
    type t
    val id : t
    (* Build from rows (the natural reading order); stored column-major. *)
    val fromRows : Vec2.t * Vec2.t -> t
    val fromCols : Vec2.t * Vec2.t -> t
    (* Column-major 4-element list. *)
    val fromList : real list -> t
    val toList   : t -> real list

    val add : t * t -> t
    val sub : t * t -> t
    val mul : t * t -> t
    val scale : real * t -> t
    val transpose : t -> t
    val det : t -> real
    val inverse : t -> t option
    val mulV : t * Vec2.t -> Vec2.t

    val fromListOpt : real list -> t option  (* NONE unless 4 elements *)
    (* get (m, row, col), row (m, i), col (m, j): zero-based; Subscript if an
       index is out of range. *)
    val get : t * int * int -> real
    val row : t * int -> Vec2.t
    val col : t * int -> Vec2.t
    val trace : t -> real
    (* outerProduct (c, r) = c * transpose r: element (i, j) is c_i * r_j *)
    val outerProduct : Vec2.t * Vec2.t -> t

    val rotate : real -> t             (* counter-clockwise, radians *)
    val scaleM : Vec2.t -> t

    val equal  : t * t -> bool
    val approx : real -> t * t -> bool
    val toString : t -> string
  end

  structure Mat3 :
  sig
    type t
    val id : t
    (* Build from rows (the natural reading order); stored column-major. *)
    val fromRows : Vec3.t * Vec3.t * Vec3.t -> t
    val fromCols : Vec3.t * Vec3.t * Vec3.t -> t
    (* Column-major 9-element list. *)
    val fromList : real list -> t
    val toList   : t -> real list

    val add : t * t -> t
    val sub : t * t -> t
    val mul : t * t -> t
    val scale : real * t -> t
    val transpose : t -> t
    val det : t -> real
    val inverse : t -> t option
    val mulV : t * Vec3.t -> Vec3.t

    val fromListOpt : real list -> t option  (* NONE unless 9 elements *)
    (* get (m, row, col), row (m, i), col (m, j): zero-based; Subscript if an
       index is out of range. *)
    val get : t * int * int -> real
    val row : t * int -> Vec3.t
    val col : t * int -> Vec3.t
    val trace : t -> real
    (* outerProduct (c, r) = c * transpose r: element (i, j) is c_i * r_j *)
    val outerProduct : Vec3.t * Vec3.t -> t

    val fromMat2 : Mat2.t -> t         (* upper-left block, rest identity *)
    val toMat2   : t -> Mat2.t         (* upper-left block *)

    (* Homogeneous 2D transforms: the point (x, y) is the column (x, y, 1). *)
    val translate : Vec2.t -> t
    val rotate    : real -> t          (* counter-clockwise, radians *)
    val scaleM    : Vec2.t -> t
    (* Apply to a 2D point (w=1) / direction (w=0). `transformPoint` divides by
       the resulting w unless it is zero; `transformPointOpt` is NONE then,
       and whenever w or a component of the result is NaN or infinite. *)
    val transformPoint    : t * Vec2.t -> Vec2.t
    val transformPointOpt : t * Vec2.t -> Vec2.t option
    val transformDir      : t * Vec2.t -> Vec2.t

    val equal  : t * t -> bool
    val approx : real -> t * t -> bool
    val toString : t -> string
  end

  structure Mat4 :
  sig
    type t
    val id : t
    val fromRows : Vec4.t * Vec4.t * Vec4.t * Vec4.t -> t
    val fromCols : Vec4.t * Vec4.t * Vec4.t * Vec4.t -> t
    val fromList : real list -> t      (* column-major, 16 elements *)
    val toList   : t -> real list

    val add : t * t -> t
    val sub : t * t -> t
    val mul : t * t -> t
    val scale : real * t -> t
    val transpose : t -> t
    val det : t -> real
    val inverse : t -> t option
    val mulV : t * Vec4.t -> Vec4.t
    (* Apply to a point (w=1) / direction (w=0), returning a Vec3. *)
    val transformPoint : t * Vec3.t -> Vec3.t
    val transformDir   : t * Vec3.t -> Vec3.t

    (* Affine builders. *)
    val translate : Vec3.t -> t
    val scaleM    : Vec3.t -> t
    (* angle (radians), axis of any length; a zero axis gives the identity *)
    val rotate    : real * Vec3.t -> t
    val rotateX   : real -> t
    val rotateY   : real -> t
    val rotateZ   : real -> t

    (* Projection / view (right-handed, GL clip space z in [-1, 1]). *)
    val perspective : { fovy : real, aspect : real, near : real, far : real } -> t
    val ortho : { left : real, right : real, bottom : real, top : real,
                  near : real, far : real } -> t
    (* General perspective frustum (`glFrustum`): right-handed, GL clip-space
       z in [-1, 1]. `perspective` is the symmetric special case. *)
    val frustum : { left : real, right : real, bottom : real, top : real,
                    near : real, far : real } -> t
    (* Always a rotation and translation. If `up` is zero or parallel to the
       view direction (within 1E~13 radians), the world axis least aligned with
       that direction is used instead; if `eye = center`, the view is along ~z. *)
    val lookAt : { eye : Vec3.t, center : Vec3.t, up : Vec3.t } -> t

    val fromListOpt : real list -> t option  (* NONE unless 16 elements *)
    (* get (m, row, col), row (m, i), col (m, j): zero-based; Subscript if an
       index is out of range. *)
    val get : t * int * int -> real
    val row : t * int -> Vec4.t
    val col : t * int -> Vec4.t
    val trace : t -> real
    (* outerProduct (c, r) = c * transpose r: element (i, j) is c_i * r_j *)
    val outerProduct : Vec4.t * Vec4.t -> t

    val toMat3   : t -> Mat3.t         (* upper-left block *)
    val fromMat3 : Mat3.t -> t         (* upper-left block, rest identity *)
    (* Inverse transpose of the upper-left 3x3, for transforming normals; NONE
       if that block is singular or the result would have a NaN or infinite
       entry. *)
    val normalMatrix : t -> Mat3.t option
    (* Inverse of an affine matrix, by inverting only its 3x3 block. NONE if
       the bottom row is not exactly (0, 0, 0, 1), the block is singular, or
       the result would have a NaN or infinite entry. *)
    val inverseAffine : t -> t option
    (* x' = x + xy*y + xz*z,  y' = yx*x + y + yz*z,  z' = zx*x + zy*y + z *)
    val shear : { xy : real, xz : real, yx : real, yz : real,
                  zx : real, zy : real } -> t
    (* As `transformPoint`, but NONE when the resulting w is zero, or w or a
       component of the result is NaN or infinite (`transformPoint` returns
       the undivided x, y, z for w = 0). *)
    val transformPointOpt : t * Vec3.t -> Vec3.t option

    (* Clip-space and handedness variants. ZO: depth in [0, 1] (near -> 0,
       far -> 1), as Vulkan, Direct3D, Metal and WebGPU expect. LH: left-handed
       eye space looking down +z, GL depth [-1, 1]; each LH matrix is the
       right-handed one with eye-space z negated. *)
    val perspectiveZO : { fovy : real, aspect : real, near : real, far : real } -> t
    val perspectiveLH : { fovy : real, aspect : real, near : real, far : real } -> t
    val orthoZO : { left : real, right : real, bottom : real, top : real,
                    near : real, far : real } -> t
    val orthoLH : { left : real, right : real, bottom : real, top : real,
                    near : real, far : real } -> t
    val frustumZO : { left : real, right : real, bottom : real, top : real,
                      near : real, far : real } -> t
    (* `perspective` with the far plane at infinity. *)
    val infinitePerspective : { fovy : real, aspect : real, near : real } -> t
    (* `perspective` from a vertical field of view and a viewport size. *)
    val perspectiveFov : { fov : real, width : real, height : real,
                           near : real, far : real } -> t
    (* `gluOrtho2D`: `ortho` with near = ~1, far = 1. *)
    val ortho2D : { left : real, right : real, bottom : real, top : real } -> t
    (* `gluPickMatrix`: maps the `delta`-sized window rectangle centred on
       `center` onto the whole of clip space; multiply it in front of the
       projection. The identity unless both deltas are positive. *)
    val pickMatrix :
      { center : Vec2.t, delta : Vec2.t,
        viewport : { x : real, y : real, width : real, height : real } } -> t
    (* `lookAt`, but NONE where `lookAt` has to substitute a direction:
       `eye = center`, or `up` zero or parallel to the view direction. Also
       NONE if an entry of the matrix is NaN or infinite (NaN input, or an eye
       so far away that the translation overflows). *)
    val lookAtOpt : { eye : Vec3.t, center : Vec3.t, up : Vec3.t } -> t option
    (* Left-handed view matrix (camera looks down +z): `lookAt` with its x and
       z rows negated. Degenerate input is handled as in `lookAt`. *)
    val lookAtLH : { eye : Vec3.t, center : Vec3.t, up : Vec3.t } -> t

    val equal  : t * t -> bool
    val approx : real -> t * t -> bool
    val toString : t -> string
  end

  structure Quat :
  sig
    type t
    (* Components in (w, x, y, z) order. *)
    val quat : real * real * real * real -> t
    val id : t
    val w : t -> real
    val x : t -> real
    val y : t -> real
    val z : t -> real
    val toList : t -> real list

    (* axis of any length, angle (radians); a zero axis gives `id` *)
    val fromAxisAngle : Vec3.t * real -> t
    val add   : t * t -> t
    val scale : real * t -> t
    val mul   : t * t -> t
    val conj  : t -> t
    val dot   : t * t -> real
    val length : t -> real
    val normalize : t -> t
    (* Rotates by the normalized quaternion, as `toMat4` does; the zero
       quaternion acts as `id`. *)
    val rotateV : t * Vec3.t -> Vec3.t
    val slerp : t * t * real -> t
    val toMat4  : t -> Mat4.t
    val fromMat3 : Mat3.t -> t

    val neg : t -> t                   (* the same rotation as q *)
    val sub : t * t -> t
    val lengthSq : t -> real
    (* NONE for the zero quaternion and for NaN or infinite components. *)
    val normalizeOpt : t -> t option
    (* Multiplicative inverse conj q / |q|^2; NONE where `normalizeOpt` is,
       and for a quaternion so short (below about 5.6E~309) that its inverse
       overflows. *)
    val inverse : t -> t option
    val toMat3   : t -> Mat3.t         (* of the normalized quaternion *)
    val fromMat4 : Mat4.t -> t         (* from the upper-left 3x3 *)
    (* Rotation angle of the normalized quaternion, in [0, 2 pi] (above pi when
       w < 0), and its unit axis; the axis of a zero rotation is +z.
       `toAxisAngle q = (axis q, angle q)`, and `fromAxisAngle (toAxisAngle q)`
       is q normalized. The other way round only the rotation survives, not
       the pair that was put in: the axis comes back at unit length, and an
       angle outside [0, 2 pi] comes back inside it, so
       `fromAxisAngle (a, ~1.0)` reports the axis ~a with the angle 1.0. *)
    val angle : t -> real
    val axis  : t -> Vec3.t
    val toAxisAngle : t -> Vec3.t * real
    (* Normalized linear interpolation along the shorter arc: cheaper than
       `slerp` and commutative, but not constant speed. *)
    val nlerp : t * t * real -> t
    (* fromTo (a, b): the shortest rotation taking the direction of a to that
       of b (any lengths): the angle between them about the axis a x b, for
       every pair whose cross product is not zero, however close to opposite.
       Exactly opposite directions, where every axis at right angles to a
       gives a shortest rotation, give a half turn about one of them; `id` if
       either vector is zero, NaN or infinite. *)
    val fromTo : Vec3.t * Vec3.t -> t
    (* The orientation whose ~z axis is `forward` and whose +y axis leans
       towards `up` (OpenGL camera convention); the inverse of the rotation in
       `Mat4.lookAt`, with the same handling of a zero or parallel `up`. `id`
       if `forward` is zero. *)
    val lookRotation : { forward : Vec3.t, up : Vec3.t } -> t

    val equal  : t * t -> bool
    val approx : real -> t * t -> bool
    val toString : t -> string
  end

  (* Map an object-space point to window coordinates given the model(view) and
     projection matrices and a viewport (`gluProject`): window x/y are in
     pixels, window z (depth) is in [0, 1]. *)
  val project :
    { obj : Vec3.t, model : Mat4.t, proj : Mat4.t,
      viewport : { x : real, y : real, width : real, height : real } }
    -> Vec3.t

  (* Inverse of `project` (`gluUnProject`): map a window coordinate (with z in
     [0, 1]) back to object space. Returns `Vec3.zero` if `proj * model` is
     singular or the result is at infinity, so it is total. *)
  val unproject :
    { win : Vec3.t, model : Mat4.t, proj : Mat4.t,
      viewport : { x : real, y : real, width : real, height : real } }
    -> Vec3.t

  (* `project`/`unproject` returning NONE where those return `Vec3.zero`:
     when w is zero or `proj * model` is singular. Also NONE when w or a
     component of the result is NaN or infinite, whether that comes from the
     point, the matrices or the viewport. The same holds for `unprojectWith`
     and the three ZO forms below. *)
  val projectOpt :
    { obj : Vec3.t, model : Mat4.t, proj : Mat4.t,
      viewport : { x : real, y : real, width : real, height : real } }
    -> Vec3.t option
  val unprojectOpt :
    { win : Vec3.t, model : Mat4.t, proj : Mat4.t,
      viewport : { x : real, y : real, width : real, height : real } }
    -> Vec3.t option

  (* `unprojectOpt` given `inv`, the inverse of `proj * model`, so that
     picking many points inverts once: unprojectWith inv {win, viewport}. *)
  val unprojectWith :
    Mat4.t
    -> { win : Vec3.t,
         viewport : { x : real, y : real, width : real, height : real } }
    -> Vec3.t option

  (* The same three for projections with clip-space depth in [0, 1] (the ZO
     builders in `Mat4`): window z is the clip depth itself. *)
  val projectZO :
    { obj : Vec3.t, model : Mat4.t, proj : Mat4.t,
      viewport : { x : real, y : real, width : real, height : real } }
    -> Vec3.t option
  val unprojectZO :
    { win : Vec3.t, model : Mat4.t, proj : Mat4.t,
      viewport : { x : real, y : real, width : real, height : real } }
    -> Vec3.t option
  val unprojectWithZO :
    Mat4.t
    -> { win : Vec3.t,
         viewport : { x : real, y : real, width : real, height : real } }
    -> Vec3.t option
end
