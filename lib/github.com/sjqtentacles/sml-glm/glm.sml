(* glm.sml

   Implementation of GLM: pure linear algebra and transforms.

   Storage: vectors and quaternions are `real` tuples; `Mat2` and `Mat3` are
   tuples of their column-major elements (m00 is row 0 / col 0) and `Mat4` is a
   16-element column-major `real vector`. Only `real` arithmetic and small
   `int` indices are used, so behaviour is byte-identical across MLton and
   Poly/ML.

   The GLSL built-ins follow the definitions in the OpenGL Shading Language
   4.60 specification, sections 8.3 (common functions) and 8.5 (geometric
   functions). The clip-space variants follow the matrices documented for
   `glFrustum`/`glOrtho`/`gluPerspective`/`gluPickMatrix` in the OpenGL 2.1
   reference pages, with the depth row re-derived for a [0, 1] depth range
   and for a left-handed eye space. *)

structure Glm :> GLM =
struct
  val pi = 3.14159265358979323846

  fun radians d = d * pi / 180.0
  fun degrees r = r * 180.0 / pi
  fun clamp (x, lo, hi) : real = if x < lo then lo else if x > hi then hi else x
  fun lerp (a, b, t) : real = a + (b - a) * t

  fun rstr r = Real.fmt (StringCvt.GEN (SOME 6)) r

  (* A sum of squares outside this range has overflowed, or lost precision by
     underflow; the vector must then be scaled down or up first. *)
  fun squaresOk s = s >= 1E~280 andalso s <= 1E300

  (* A usable divisor: false for zero, infinity and NaN. *)
  fun canDivide m = m > 0.0 andalso Real.isFinite m

  (* True if the determinant d cannot be told from zero. `bound` is the same sum
     of products with every term taken positive, so rounding in the elements and
     in d itself is a small multiple of the machine epsilon times `bound`. *)
  fun isSingular (d, bound) = Real.abs d <= 1E~14 * bound

  (* True for the squared length of a vector that `normalize` managed to make
     unit length; false for zero, and for NaN and infinite components. *)
  fun isUnit (s : real) = s > 0.5 andalso s < 2.0

  (* GLSL 4.60 section 8.3 scalars. The Vec structures below define functions
     of the same names, so they reach these through the *R aliases. *)
  (* x - floor x rounds up to exactly 1.0 for a tiny negative x (~1E~20);
     the largest real below 1 keeps the result in [0, 1). NaN passes through
     (and an infinite x gives NaN), since the comparison is then false. *)
  val belowOne = Real.nextAfter (1.0, 0.0)
  fun fract (x : real) =
    let val r = x - Real.realFloor x in if r >= 1.0 then belowOne else r end
  fun sign (x : real) = if x > 0.0 then 1.0 else if x < 0.0 then ~1.0 else 0.0
  fun step (edge : real, x : real) = if x < edge then 0.0 else 1.0
  fun hermite (t : real) = t * t * (3.0 - 2.0 * t)
  (* smoothstep when edge1 - edge0 is not finite. Finite edges whose
     difference overflows are halved first. With an infinite edge the result
     is the limit as that edge goes to infinity: every x strictly between the
     edges is infinitely far from the infinite one, and half way when both
     are infinite. Reversed edges mirror the curve, as in the ordinary case. *)
  fun smoothstepWide (e0 : real, e1 : real, x : real) : real =
    if Real.isNan e0 orelse Real.isNan e1 orelse Real.isNan x then e0 + e1 + x
    else if Real.isFinite e0 andalso Real.isFinite e1 then
      hermite (clamp ((x * 0.5 - e0 * 0.5) / (e1 * 0.5 - e0 * 0.5), 0.0, 1.0))
    else
      let
        val rising = e0 < e1
        val (lo, hi) = if rising then (e0, e1) else (e1, e0)
        val r = if x <= lo then 0.0
                else if x >= hi then 1.0
                else if Real.isFinite hi then 1.0
                else if Real.isFinite lo then 0.0
                else 0.5
      in if rising then r else 1.0 - r end
  fun smoothstep (e0 : real, e1 : real, x : real) =
    if Real.== (e0, e1) then step (e0, x)
    else
      let val d = e1 - e0
      in
        if Real.isFinite d then hermite (clamp ((x - e0) / d, 0.0, 1.0))
        else smoothstepWide (e0, e1, x)
      end
  (* GLSL min and max: `y < x ? y : x` and `x < y ? y : x`. Unlike `Real.min`
     and `Real.max` these are the same on every compiler for 0.0 against ~0.0
     (the first argument is returned) and for NaN (the first argument is
     returned whenever either is NaN). *)
  fun minR (x : real, y : real) = if y < x then y else x
  fun maxR (x : real, y : real) = if x < y then y else x
  fun finite2 (a, b) = Real.isFinite a andalso Real.isFinite b
  fun finite3 (a, b, c) = finite2 (a, b) andalso Real.isFinite c
  fun finite4 (a, b, c, d) = finite2 (a, b) andalso finite2 (c, d)
  val fractR = fract
  val signR = sign
  val clampR = clamp

  (* GLSL 4.60 section 8.5, written once over the operations of any vector
     size. I is the incident vector, N the (unit) normal. *)
  fun reflectWith (dot, sub, scale) (i, n) =
    sub (i, scale (2.0 * dot (n, i), n))
  fun refractWith (dot, sub, scale, zero) (i, n, eta : real) =
    let
      val d : real = dot (n, i)
      val k = 1.0 - eta * eta * (1.0 - d * d)
    in
      if k < 0.0 then zero   (* total internal reflection *)
      else sub (scale (eta, i), scale (eta * d + Math.sqrt k, n))
    end
  fun faceforwardWith (dot, neg) (n, i, nref) =
    if dot (nref, i) < 0.0 then n else neg n
  fun projectOntoWith (dot, scale, normalize) (a, b) =
    let val n = normalize b in scale (dot (a, n), n) end
  (* 2 atan2 (|a - b|, |a + b|) on the unit vectors: unlike acos of the dot
     product it keeps full precision near 0 and pi. *)
  fun angleWith (lengthSq, length, add, sub, normalize) (a, b) =
    let
      val a' = normalize a and b' = normalize b
    in
      if isUnit (lengthSq a') andalso isUnit (lengthSq b')
      then 2.0 * Math.atan2 (length (sub (a', b')), length (add (a', b')))
      else 0.0
    end

  structure Vec2 =
  struct
    type t = real * real
    fun v p = p
    fun x (a, _) = a
    fun y (_, b) = b
    val zero = (0.0, 0.0)
    fun toList (a, b) = [a, b]

    fun add ((a,b),(c,d)) : t = (a+c, b+d)
    fun sub ((a,b),(c,d)) : t = (a-c, b-d)
    fun mulc ((a,b),(c,d)) : t = (a*c, b*d)
    fun scale (s,(a,b)) : t = (s*a, s*b)
    fun neg (a,b) : t = (~a, ~b)

    fun dot ((a,b),(c,d)) : real = a*c + b*d
    fun lengthSq u = dot (u, u)
    fun maxAbs (a,b) = Real.max (Real.abs a, Real.abs b)
    fun divide ((a,b), m) : t = (a/m, b/m)
    fun length u =
      let val s = lengthSq u and m = maxAbs u
      in if squaresOk s orelse not (canDivide m) then Math.sqrt s
         else m * Math.sqrt (lengthSq (divide (u, m))) end
    fun dist (u, w) = length (sub (u, w))
    fun normalize u =
      let
        val s = lengthSq u and m = maxAbs u
        fun unit w = scale (1.0 / Math.sqrt (lengthSq w), w)
      in
        if squaresOk s then unit u
        else if canDivide m then unit (divide (u, m))
        else if Real.== (m, 0.0) then zero
        else unit u
      end
    fun lerp ((a,b),(c,d),t) : t = (a+(c-a)*t, b+(d-b)*t)

    fun equal ((a,b),(c,d)) = Real.== (a,c) andalso Real.== (b,d)
    fun approx eps ((a,b),(c,d)) =
      Real.abs (a-c) <= eps andalso Real.abs (b-d) <= eps
    fun toString (a,b) = "(" ^ rstr a ^ ", " ^ rstr b ^ ")"

    val one = (1.0, 1.0)
    val unitX = (1.0, 0.0)
    val unitY = (0.0, 1.0)
    fun fromList ([a,b] : real list) : t option = SOME (a, b)
      | fromList _ = NONE
    fun map (f : real -> real) ((a,b) : t) : t = (f a, f b)
    fun map2 (f : real * real -> real) ((a,b) : t, (c,d) : t) : t =
      (f (a,c), f (b,d))
    fun clamp ((a,b) : t, (l1,l2) : t, (h1,h2) : t) : t =
      (clampR (a,l1,h1), clampR (b,l2,h2))

    fun normalizeOpt u =
      let val n = normalize u in if isUnit (lengthSq n) then SOME n else NONE end
    fun toTuple (u : t) = u
    fun min p = map2 minR p
    fun max p = map2 maxR p
    fun abs u = map Real.abs u
    fun floor u = map Real.realFloor u
    fun ceil u = map Real.realCeil u
    fun fract u = map fractR u
    fun sign u = map signR u
    fun reflect p = reflectWith (dot, sub, scale) p
    fun refract p = refractWith (dot, sub, scale, zero) p
    fun faceforward p = faceforwardWith (dot, neg) p
    fun projectOnto p = projectOntoWith (dot, scale, normalize) p
    fun angle p = angleWith (lengthSq, length, add, sub, normalize) p

    (* the vector turned a quarter turn counter-clockwise *)
    fun perp ((a,b) : t) : t = (0.0 - b, a)
    (* z component of the 3D cross product: |u| |w| sin (angle from u to w) *)
    fun cross ((a,b) : t, (c,d) : t) : real = a*d - b*c
    fun rotate (angle, (a,b) : t) : t =
      let val c = Math.cos angle and s = Math.sin angle
      in (c*a - s*b, s*a + c*b) end
  end

  structure Vec3 =
  struct
    type t = real * real * real
    fun v p = p
    fun x (a,_,_) = a
    fun y (_,b,_) = b
    fun z (_,_,c) = c
    val zero = (0.0, 0.0, 0.0)
    fun toList (a,b,c) = [a,b,c]

    fun add ((a,b,c),(d,e,f)) : t = (a+d, b+e, c+f)
    fun sub ((a,b,c),(d,e,f)) : t = (a-d, b-e, c-f)
    fun mulc ((a,b,c),(d,e,f)) : t = (a*d, b*e, c*f)
    fun scale (s,(a,b,c)) : t = (s*a, s*b, s*c)
    fun neg (a,b,c) : t = (~a, ~b, ~c)

    fun dot ((a,b,c),(d,e,f)) : real = a*d + b*e + c*f
    fun cross ((a,b,c),(d,e,f)) : t = (b*f - c*e, c*d - a*f, a*e - b*d)
    fun lengthSq u = dot (u, u)
    fun maxAbs (a,b,c) = Real.max (Real.max (Real.abs a, Real.abs b), Real.abs c)
    fun divide ((a,b,c), m) : t = (a/m, b/m, c/m)
    fun length u =
      let val s = lengthSq u and m = maxAbs u
      in if squaresOk s orelse not (canDivide m) then Math.sqrt s
         else m * Math.sqrt (lengthSq (divide (u, m))) end
    fun dist (u, w) = length (sub (u, w))
    fun normalize u =
      let
        val s = lengthSq u and m = maxAbs u
        fun unit w = scale (1.0 / Math.sqrt (lengthSq w), w)
      in
        if squaresOk s then unit u
        else if canDivide m then unit (divide (u, m))
        else if Real.== (m, 0.0) then zero
        else unit u
      end
    fun lerp ((a,b,c),(d,e,f),t) : t = (a+(d-a)*t, b+(e-b)*t, c+(f-c)*t)

    fun equal ((a,b,c),(d,e,f)) =
      Real.== (a,d) andalso Real.== (b,e) andalso Real.== (c,f)
    fun approx eps ((a,b,c),(d,e,f)) =
      Real.abs (a-d) <= eps andalso Real.abs (b-e) <= eps
      andalso Real.abs (c-f) <= eps
    fun toString (a,b,c) = "(" ^ rstr a ^ ", " ^ rstr b ^ ", " ^ rstr c ^ ")"

    val one = (1.0, 1.0, 1.0)
    val unitX = (1.0, 0.0, 0.0)
    val unitY = (0.0, 1.0, 0.0)
    val unitZ = (0.0, 0.0, 1.0)
    fun fromList ([a,b,c] : real list) : t option = SOME (a, b, c)
      | fromList _ = NONE
    fun map (f : real -> real) ((a,b,c) : t) : t = (f a, f b, f c)
    fun map2 (f : real * real -> real) ((a,b,c) : t, (d,e,g) : t) : t =
      (f (a,d), f (b,e), f (c,g))
    fun clamp ((a,b,c) : t, (l1,l2,l3) : t, (h1,h2,h3) : t) : t =
      (clampR (a,l1,h1), clampR (b,l2,h2), clampR (c,l3,h3))

    fun normalizeOpt u =
      let val n = normalize u in if isUnit (lengthSq n) then SOME n else NONE end
    fun toTuple (u : t) = u
    fun min p = map2 minR p
    fun max p = map2 maxR p
    fun abs u = map Real.abs u
    fun floor u = map Real.realFloor u
    fun ceil u = map Real.realCeil u
    fun fract u = map fractR u
    fun sign u = map signR u
    fun reflect p = reflectWith (dot, sub, scale) p
    fun refract p = refractWith (dot, sub, scale, zero) p
    fun faceforward p = faceforwardWith (dot, neg) p
    fun projectOnto p = projectOntoWith (dot, scale, normalize) p
    fun angle p = angleWith (lengthSq, length, add, sub, normalize) p

    fun fromVec2 ((a,b) : Vec2.t, c) : t = (a, b, c)
    fun xy ((a,b,_) : t) : Vec2.t = (a, b)
  end

  structure Vec4 =
  struct
    type t = real * real * real * real
    fun v p = p
    fun x (a,_,_,_) = a
    fun y (_,b,_,_) = b
    fun z (_,_,c,_) = c
    fun w (_,_,_,d) = d
    val zero = (0.0, 0.0, 0.0, 0.0)
    fun toList (a,b,c,d) = [a,b,c,d]

    fun add ((a,b,c,d),(e,f,g,h)) : t = (a+e, b+f, c+g, d+h)
    fun sub ((a,b,c,d),(e,f,g,h)) : t = (a-e, b-f, c-g, d-h)
    fun mulc ((a,b,c,d),(e,f,g,h)) : t = (a*e, b*f, c*g, d*h)
    fun scale (s,(a,b,c,d)) : t = (s*a, s*b, s*c, s*d)
    fun neg (a,b,c,d) : t = (~a, ~b, ~c, ~d)

    fun dot ((a,b,c,d),(e,f,g,h)) : real = a*e + b*f + c*g + d*h
    fun lengthSq u = dot (u, u)
    fun maxAbs (a,b,c,d) = Real.max (Real.max (Real.max (Real.abs a, Real.abs b), Real.abs c), Real.abs d)
    fun divide ((a,b,c,d), m) : t = (a/m, b/m, c/m, d/m)
    fun length u =
      let val s = lengthSq u and m = maxAbs u
      in if squaresOk s orelse not (canDivide m) then Math.sqrt s
         else m * Math.sqrt (lengthSq (divide (u, m))) end
    fun dist (u, ww) = length (sub (u, ww))
    fun normalize u =
      let
        val s = lengthSq u and m = maxAbs u
        fun unit w = scale (1.0 / Math.sqrt (lengthSq w), w)
      in
        if squaresOk s then unit u
        else if canDivide m then unit (divide (u, m))
        else if Real.== (m, 0.0) then zero
        else unit u
      end
    fun lerp ((a,b,c,d),(e,f,g,h),t) : t =
      (a+(e-a)*t, b+(f-b)*t, c+(g-c)*t, d+(h-d)*t)

    fun equal ((a,b,c,d),(e,f,g,h)) =
      Real.== (a,e) andalso Real.== (b,f) andalso Real.== (c,g)
      andalso Real.== (d,h)
    fun approx eps ((a,b,c,d),(e,f,g,h)) =
      Real.abs (a-e) <= eps andalso Real.abs (b-f) <= eps
      andalso Real.abs (c-g) <= eps andalso Real.abs (d-h) <= eps
    fun toString (a,b,c,d) =
      "(" ^ rstr a ^ ", " ^ rstr b ^ ", " ^ rstr c ^ ", " ^ rstr d ^ ")"

    val one = (1.0, 1.0, 1.0, 1.0)
    val unitX = (1.0, 0.0, 0.0, 0.0)
    val unitY = (0.0, 1.0, 0.0, 0.0)
    val unitZ = (0.0, 0.0, 1.0, 0.0)
    val unitW = (0.0, 0.0, 0.0, 1.0)
    fun fromList ([a,b,c,d] : real list) : t option = SOME (a, b, c, d)
      | fromList _ = NONE
    fun map (f : real -> real) ((a,b,c,d) : t) : t = (f a, f b, f c, f d)
    fun map2 (f : real * real -> real) ((a,b,c,d) : t, (e,g,h,i) : t) : t =
      (f (a,e), f (b,g), f (c,h), f (d,i))
    fun clamp ((a,b,c,d) : t, (l1,l2,l3,l4) : t, (h1,h2,h3,h4) : t) : t =
      (clampR (a,l1,h1), clampR (b,l2,h2), clampR (c,l3,h3), clampR (d,l4,h4))

    fun normalizeOpt u =
      let val n = normalize u in if isUnit (lengthSq n) then SOME n else NONE end
    fun toTuple (u : t) = u
    fun min p = map2 minR p
    fun max p = map2 maxR p
    fun abs u = map Real.abs u
    fun floor u = map Real.realFloor u
    fun ceil u = map Real.realCeil u
    fun fract u = map fractR u
    fun sign u = map signR u
    fun reflect p = reflectWith (dot, sub, scale) p
    fun refract p = refractWith (dot, sub, scale, zero) p
    fun faceforward p = faceforwardWith (dot, neg) p
    fun projectOnto p = projectOntoWith (dot, scale, normalize) p
    fun angle p = angleWith (lengthSq, length, add, sub, normalize) p

    fun fromVec3 ((a,b,c) : Vec3.t, d) : t = (a, b, c, d)
    fun xyz ((a,b,c,_) : t) : Vec3.t = (a, b, c)
  end

  fun matToString (label, els) =
    label ^ "[" ^ String.concatWith ", " (List.map rstr els) ^ "]"

  structure Mat2 =
  struct
    (* Column-major: (m00,m10, m01,m11) where mRC is row R, column C. *)
    type t = real * real * real * real

    val id = (1.0,0.0, 0.0,1.0)

    fun fromCols ((a,b),(c,d)) : t = (a,b, c,d)
    fun fromRows ((a,b),(c,d)) : t = (a,c, b,d)   (* rows -> column-major *)
    fun fromList [a,b,c,d] = (a,b,c,d)
      | fromList _ = raise Fail "Mat2.fromList: need 4 elements"
    fun toList (a,b,c,d) = [a,b,c,d]

    fun add ((a,b,c,d),(a',b',c',d')) : t = (a+a',b+b',c+c',d+d')
    fun sub ((a,b,c,d),(a',b',c',d')) : t = (a-a',b-b',c-c',d-d')
    fun scale (s,(a,b,c,d)) : t = (s*a,s*b,s*c,s*d)

    (* result row i, col j = sum_k A[i,k] B[k,j]; stored column-major. *)
    fun mul ((a00,a10, a01,a11) : t, (b00,b10, b01,b11) : t) : t =
      (a00*b00 + a01*b10,   (* r00 *)
       a10*b00 + a11*b10,   (* r10 *)
       a00*b01 + a01*b11,   (* r01 *)
       a10*b01 + a11*b11)   (* r11 *)

    fun transpose ((m00,m10, m01,m11) : t) : t = (m00,m01, m10,m11)

    fun det ((m00,m10, m01,m11) : t) : real = m00*m11 - m01*m10

    fun detBound ((m00,m10, m01,m11) : t) : real =
      Real.abs (m00*m11) + Real.abs (m01*m10)

    fun inverse (m as (m00,m10, m01,m11) : t) : t option =
      let
        val d = det m
      in
        if isSingular (d, detBound m) then NONE
        else
          let val inv = 1.0 / d
          in SOME (m11*inv, ~m10*inv, ~m01*inv, m00*inv) end
      end

    fun mulV ((m00,m10, m01,m11) : t, (x,y)) : Vec2.t =
      (m00*x + m01*y, m10*x + m11*y)

    fun equal (a, b) =
      ListPair.allEq (fn (p,q) => Real.== (p,q)) (toList a, toList b)
    fun approx eps (a, b) =
      ListPair.all (fn (p,q) => Real.abs (p-q) <= eps) (toList a, toList b)
    fun toString m = matToString ("Mat2", toList m)

    fun fromListOpt ([a,b,c,d] : real list) : t option = SOME (a,b,c,d)
      | fromListOpt _ = NONE

    fun col ((a,b,c,d) : t, j) : Vec2.t =
      case j of 0 => (a,b) | 1 => (c,d) | _ => raise Subscript
    fun row ((a,b,c,d) : t, i) : Vec2.t =
      case i of 0 => (a,c) | 1 => (b,d) | _ => raise Subscript
    fun get (m, i, j) : real =
      let val (x, y) = col (m, j)
      in case i of 0 => x | 1 => y | _ => raise Subscript end
    fun trace ((a,_,_,d) : t) : real = a + d
    (* outerProduct (c, r) = c * transpose r, as GLSL: element (i, j) = c_i r_j *)
    fun outerProduct ((c0,c1) : Vec2.t, (r0,r1) : Vec2.t) : t =
      (c0*r0, c1*r0, c0*r1, c1*r1)

    fun rotate angle : t =
      let val c = Math.cos angle and s = Math.sin angle
      in (c, s, 0.0 - s, c) end
    fun scaleM ((sx, sy) : Vec2.t) : t = (sx, 0.0, 0.0, sy)
  end

  structure Mat3 =
  struct
    (* Column-major: (m00,m10,m20, m01,m11,m21, m02,m12,m22) where mRC is
       row R, column C. *)
    type t = real * real * real * real * real * real * real * real * real

    val id = (1.0,0.0,0.0, 0.0,1.0,0.0, 0.0,0.0,1.0)

    fun fromCols ((a,b,c),(d,e,f),(g,h,i)) = (a,b,c,d,e,f,g,h,i)
    fun fromRows ((a,b,c),(d,e,f),(g,h,i)) =
      (* rows -> column-major *)
      (a,d,g, b,e,h, c,f,i)
    fun fromList [a,b,c,d,e,f,g,h,i] = (a,b,c,d,e,f,g,h,i)
      | fromList _ = raise Fail "Mat3.fromList: need 9 elements"
    fun toList (a,b,c,d,e,f,g,h,i) = [a,b,c,d,e,f,g,h,i]

    fun add ((a,b,c,d,e,f,g,h,i),(a',b',c',d',e',f',g',h',i')) : t =
      (a+a',b+b',c+c',d+d',e+e',f+f',g+g',h+h',i+i')
    fun sub ((a,b,c,d,e,f,g,h,i),(a',b',c',d',e',f',g',h',i')) : t =
      (a-a',b-b',c-c',d-d',e-e',f-f',g-g',h-h',i-i')
    fun scale (s,(a,b,c,d,e,f,g,h,i)) : t =
      (s*a,s*b,s*c,s*d,s*e,s*f,s*g,s*h,s*i)

    (* element access by (row, col), column-major storage *)
    (* m = (m00,m10,m20, m01,m11,m21, m02,m12,m22) *)
    (* These matrix routines route their many real intermediates through a
     * mutable array rather than binding them all as simultaneously-live locals.
     * That keeps floating-point register pressure low enough to dodge Poly/ML's
     * native-codegen bugs ("asFPReg"/"getAllocatedGenReg raised while
     * compiling") on large straight-line real arithmetic. Behaviour is
     * identical to the obvious tuple version. *)
    fun mul ((a00,a10,a20, a01,a11,a21, a02,a12,a22) : t,
             (b00,b10,b20, b01,b11,b21, b02,b12,b22) : t) : t =
      let
        val r = Array.array (9, 0.0)
        (* result row i, col j = sum_k A[i,k] B[k,j]; stored column-major. *)
        val () = Array.update (r, 0, a00*b00 + a01*b10 + a02*b20)  (* r00 *)
        val () = Array.update (r, 1, a10*b00 + a11*b10 + a12*b20)  (* r10 *)
        val () = Array.update (r, 2, a20*b00 + a21*b10 + a22*b20)  (* r20 *)
        val () = Array.update (r, 3, a00*b01 + a01*b11 + a02*b21)  (* r01 *)
        val () = Array.update (r, 4, a10*b01 + a11*b11 + a12*b21)  (* r11 *)
        val () = Array.update (r, 5, a20*b01 + a21*b11 + a22*b21)  (* r21 *)
        val () = Array.update (r, 6, a00*b02 + a01*b12 + a02*b22)  (* r02 *)
        val () = Array.update (r, 7, a10*b02 + a11*b12 + a12*b22)  (* r12 *)
        val () = Array.update (r, 8, a20*b02 + a21*b12 + a22*b22)  (* r22 *)
        fun g i = Array.sub (r, i)
      in
        (g 0, g 1, g 2, g 3, g 4, g 5, g 6, g 7, g 8)
      end

    fun transpose ((m00,m10,m20, m01,m11,m21, m02,m12,m22) : t) : t =
      (m00,m01,m02, m10,m11,m12, m20,m21,m22)

    fun det ((m00,m10,m20, m01,m11,m21, m02,m12,m22) : t) : real =
      m00*(m11*m22 - m12*m21)
      - m01*(m10*m22 - m12*m20)
      + m02*(m10*m21 - m11*m20)

    fun detBound ((m00,m10,m20, m01,m11,m21, m02,m12,m22) : t) : real =
      let
        fun minor (a, b, c, d) = Real.abs (a*b) + Real.abs (c*d)
      in
        Real.abs m00 * minor (m11, m22, m12, m21)
        + Real.abs m01 * minor (m10, m22, m12, m20)
        + Real.abs m02 * minor (m10, m21, m11, m20)
      end

    fun inverse (m as (m00,m10,m20, m01,m11,m21, m02,m12,m22) : t) : t option =
      let
        val d = det m
      in
        if isSingular (d, detBound m) then NONE
        else
          let
            val inv = 1.0 / d
            (* cofactors into an array, then inverse[r,c] = inv * cofactor[c,r];
               result stored column-major. *)
            val c = Array.array (9, 0.0)
            val () = Array.update (c, 0,  (m11*m22 - m12*m21))  (* c00 *)
            val () = Array.update (c, 1, ~(m10*m22 - m12*m20))  (* c01 *)
            val () = Array.update (c, 2,  (m10*m21 - m11*m20))  (* c02 *)
            val () = Array.update (c, 3, ~(m01*m22 - m02*m21))  (* c10 *)
            val () = Array.update (c, 4,  (m00*m22 - m02*m20))  (* c11 *)
            val () = Array.update (c, 5, ~(m00*m21 - m01*m20))  (* c12 *)
            val () = Array.update (c, 6,  (m01*m12 - m02*m11))  (* c20 *)
            val () = Array.update (c, 7, ~(m00*m12 - m02*m10))  (* c21 *)
            val () = Array.update (c, 8,  (m00*m11 - m01*m10))  (* c22 *)
            fun co i = inv * Array.sub (c, i)
          in
            (* (i00,i10,i20, i01,i11,i21, i02,i12,i22)
               where i[r,c] = inv*cofactor[c,r] *)
            SOME (co 0, co 1, co 2, co 3, co 4, co 5, co 6, co 7, co 8)
          end
      end

    fun mulV ((m00,m10,m20, m01,m11,m21, m02,m12,m22) : t,(x,y,z)) : Vec3.t =
      (m00*x + m01*y + m02*z,
       m10*x + m11*y + m12*z,
       m20*x + m21*y + m22*z)

    fun equal (a, b) =
      ListPair.allEq (fn (p,q) => Real.== (p,q)) (toList a, toList b)
    fun approx eps (a, b) =
      ListPair.all (fn (p,q) => Real.abs (p-q) <= eps) (toList a, toList b)
    fun toString m = matToString ("Mat3", toList m)

    fun fromListOpt ([a,b,c,d,e,f,g,h,i] : real list) : t option =
          SOME (a,b,c,d,e,f,g,h,i)
      | fromListOpt _ = NONE

    fun col ((a,b,c,d,e,f,g,h,i) : t, j) : Vec3.t =
      case j of 0 => (a,b,c) | 1 => (d,e,f) | 2 => (g,h,i)
              | _ => raise Subscript
    fun row (m, i) : Vec3.t = col (transpose m, i)
    fun get (m, i, j) : real =
      let val (x, y, z) = col (m, j)
      in case i of 0 => x | 1 => y | 2 => z | _ => raise Subscript end
    fun trace ((a,_,_,_,e,_,_,_,i) : t) : real = a + e + i
    fun outerProduct ((c0,c1,c2) : Vec3.t, (r0,r1,r2) : Vec3.t) : t =
      (c0*r0, c1*r0, c2*r0,  c0*r1, c1*r1, c2*r1,  c0*r2, c1*r2, c2*r2)

    fun fromMat2 ((a,b,c,d) : Mat2.t) : t =
      (a,b,0.0, c,d,0.0, 0.0,0.0,1.0)
    fun toMat2 ((a,b,_,d,e,_,_,_,_) : t) : Mat2.t = (a,b,d,e)

    (* Homogeneous 2D transforms: the point (x, y) is the column (x, y, 1). *)
    fun translate ((x, y) : Vec2.t) : t = (1.0,0.0,0.0, 0.0,1.0,0.0, x,y,1.0)
    fun rotate angle : t =
      let val c = Math.cos angle and s = Math.sin angle
      in (c,s,0.0, 0.0 - s,c,0.0, 0.0,0.0,1.0) end
    fun scaleM ((sx, sy) : Vec2.t) : t = (sx,0.0,0.0, 0.0,sy,0.0, 0.0,0.0,1.0)
    fun transformPoint (m, (x, y) : Vec2.t) : Vec2.t =
      let val (rx, ry, rw) = mulV (m, (x, y, 1.0))
      in if Real.== (rw, 0.0) then (rx, ry) else (rx/rw, ry/rw) end
    fun transformPointOpt (m, (x, y) : Vec2.t) : Vec2.t option =
      let val (rx, ry, rw) = mulV (m, (x, y, 1.0))
        val r = (rx/rw, ry/rw)
      in if canDivide (Real.abs rw) andalso finite2 r then SOME r else NONE end
    fun transformDir (m, (x, y) : Vec2.t) : Vec2.t =
      let val (rx, ry, _) = mulV (m, (x, y, 0.0)) in (rx, ry) end
  end

  structure Mat4 =
  struct
    (* Column-major, 16 elements in a vector. Index (row r, col c) = c*4 + r. *)
    type t = real vector

    fun idx (m : t, r, c) : real = Vector.sub (m, c*4 + r)

    val id = Vector.fromList
      [1.0,0.0,0.0,0.0,
       0.0,1.0,0.0,0.0,
       0.0,0.0,1.0,0.0,
       0.0,0.0,0.0,1.0]

    fun fromList xs =
      if List.length xs = 16 then Vector.fromList xs
      else raise Fail "Mat4.fromList: need 16 elements"
    fun toList m = Vector.foldr (op ::) [] m

    fun fromCols ((a,b,c,d),(e,f,g,h),(i,j,k,l),(m,n,p,q)) =
      Vector.fromList [a,b,c,d, e,f,g,h, i,j,k,l, m,n,p,q]
    fun fromRows ((a,b,c,d),(e,f,g,h),(i,j,k,l),(m,n,p,q)) =
      (* rows -> column major *)
      Vector.fromList [a,e,i,m, b,f,j,n, c,g,k,p, d,h,l,q]

    fun binop (f : real * real -> real) (a, b) =
      Vector.tabulate (16, fn k => f (Vector.sub (a,k), Vector.sub (b,k)))
    fun add p = binop (op +) p
    fun sub p = binop (op -) p
    fun scale (s : real, m) = Vector.map (fn e => s*e) m

    fun mul (a, b) =
      Vector.tabulate (16, fn k =>
        let val c = k div 4   (* column of result *)
            val r = k mod 4   (* row of result *)
        in idx (a,r,0)*idx (b,0,c) + idx (a,r,1)*idx (b,1,c)
           + idx (a,r,2)*idx (b,2,c) + idx (a,r,3)*idx (b,3,c)
        end)

    fun transpose m =
      Vector.tabulate (16, fn k =>
        let val c = k div 4 val r = k mod 4 in idx (m, c, r) end)

    fun mulV (m, (x,y,z,w)) =
      (idx(m,0,0)*x + idx(m,0,1)*y + idx(m,0,2)*z + idx(m,0,3)*w,
       idx(m,1,0)*x + idx(m,1,1)*y + idx(m,1,2)*z + idx(m,1,3)*w,
       idx(m,2,0)*x + idx(m,2,1)*y + idx(m,2,2)*z + idx(m,2,3)*w,
       idx(m,3,0)*x + idx(m,3,1)*y + idx(m,3,2)*z + idx(m,3,3)*w)

    fun transformPoint (m, (x,y,z)) =
      let val (rx,ry,rz,rw) = mulV (m, (x,y,z,1.0))
      in if Real.== (rw, 0.0) then (rx,ry,rz)
         else (rx/rw, ry/rw, rz/rw) end
    fun transformDir (m, (x,y,z)) =
      let val (rx,ry,rz,_) = mulV (m, (x,y,z,0.0)) in (rx,ry,rz) end

    (* Laplace expansion for determinant and inverse via adjugate. *)
    fun det m =
      let
        fun e (r,c) = idx (m,r,c)
        val s0 = e(0,0)*e(1,1) - e(1,0)*e(0,1)
        val s1 = e(0,0)*e(1,2) - e(1,0)*e(0,2)
        val s2 = e(0,0)*e(1,3) - e(1,0)*e(0,3)
        val s3 = e(0,1)*e(1,2) - e(1,1)*e(0,2)
        val s4 = e(0,1)*e(1,3) - e(1,1)*e(0,3)
        val s5 = e(0,2)*e(1,3) - e(1,2)*e(0,3)
        val c5 = e(2,2)*e(3,3) - e(3,2)*e(2,3)
        val c4 = e(2,1)*e(3,3) - e(3,1)*e(2,3)
        val c3 = e(2,1)*e(3,2) - e(3,1)*e(2,2)
        val c2 = e(2,0)*e(3,3) - e(3,0)*e(2,3)
        val c1 = e(2,0)*e(3,2) - e(3,0)*e(2,2)
        val c0 = e(2,0)*e(3,1) - e(3,0)*e(2,1)
      in
        s0*c5 - s1*c4 + s2*c3 + s3*c2 - s4*c1 + s5*c0
      end

    (* the expansion in `det` with every product taken positive *)
    fun detBound m =
      let
        fun minor (r1, r2) (c1, c2) =
          Real.abs (idx (m,r1,c1) * idx (m,r2,c2))
          + Real.abs (idx (m,r2,c1) * idx (m,r1,c2))
        fun term (cs, cs') = minor (0,1) cs * minor (2,3) cs'
      in
        List.foldl (fn (p, acc) => acc + term p) 0.0
          [((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2)),
           ((1,2),(0,3)), ((1,3),(0,2)), ((2,3),(0,1))]
      end

    fun inverse m =
      let
        fun e (r,c) = idx (m,r,c)
        val s0 = e(0,0)*e(1,1) - e(1,0)*e(0,1)
        val s1 = e(0,0)*e(1,2) - e(1,0)*e(0,2)
        val s2 = e(0,0)*e(1,3) - e(1,0)*e(0,3)
        val s3 = e(0,1)*e(1,2) - e(1,1)*e(0,2)
        val s4 = e(0,1)*e(1,3) - e(1,1)*e(0,3)
        val s5 = e(0,2)*e(1,3) - e(1,2)*e(0,3)
        val c5 = e(2,2)*e(3,3) - e(3,2)*e(2,3)
        val c4 = e(2,1)*e(3,3) - e(3,1)*e(2,3)
        val c3 = e(2,1)*e(3,2) - e(3,1)*e(2,2)
        val c2 = e(2,0)*e(3,3) - e(3,0)*e(2,3)
        val c1 = e(2,0)*e(3,2) - e(3,0)*e(2,2)
        val c0 = e(2,0)*e(3,1) - e(3,0)*e(2,1)
        val d = s0*c5 - s1*c4 + s2*c3 + s3*c2 - s4*c1 + s5*c0
      in
        if isSingular (d, detBound m) then NONE
        else
          let
            val invd = 1.0 / d
            fun ne (r,c) = ~(e (r,c))
            (* Compute the 16 entries one at a time straight into a mutable
               array (row-major here), so they are never all simultaneously
               live. This keeps Poly/ML's native codegen from exhausting FP
               registers ("asFPReg raised while compiling"). *)
            val b = Array.array (16, 0.0)
            fun set (i, v) = Array.update (b, i, v * invd)
            val () = set (0,   e(1,1)*c5 - e(1,2)*c4 + e(1,3)*c3)
            val () = set (1,  ne(0,1)*c5 + e(0,2)*c4 - e(0,3)*c3)
            val () = set (2,   e(3,1)*s5 - e(3,2)*s4 + e(3,3)*s3)
            val () = set (3,  ne(2,1)*s5 + e(2,2)*s4 - e(2,3)*s3)
            val () = set (4,  ne(1,0)*c5 + e(1,2)*c2 - e(1,3)*c1)
            val () = set (5,   e(0,0)*c5 - e(0,2)*c2 + e(0,3)*c1)
            val () = set (6,  ne(3,0)*s5 + e(3,2)*s2 - e(3,3)*s1)
            val () = set (7,   e(2,0)*s5 - e(2,2)*s2 + e(2,3)*s1)
            val () = set (8,   e(1,0)*c4 - e(1,1)*c2 + e(1,3)*c0)
            val () = set (9,  ne(0,0)*c4 + e(0,1)*c2 - e(0,3)*c0)
            val () = set (10,  e(3,0)*s4 - e(3,1)*s2 + e(3,3)*s0)
            val () = set (11, ne(2,0)*s4 + e(2,1)*s2 - e(2,3)*s0)
            val () = set (12, ne(1,0)*c3 + e(1,1)*c1 - e(1,2)*c0)
            val () = set (13,  e(0,0)*c3 - e(0,1)*c1 + e(0,2)*c0)
            val () = set (14, ne(3,0)*s3 + e(3,1)*s1 - e(3,2)*s0)
            val () = set (15,  e(2,0)*s3 - e(2,1)*s1 + e(2,2)*s0)
            fun g (r, c) = Array.sub (b, r*4 + c)
          in
            SOME (fromRows ((g(0,0),g(0,1),g(0,2),g(0,3)),
                            (g(1,0),g(1,1),g(1,2),g(1,3)),
                            (g(2,0),g(2,1),g(2,2),g(2,3)),
                            (g(3,0),g(3,1),g(3,2),g(3,3))))
          end
      end

    fun translate (x,y,z) =
      fromRows ((1.0,0.0,0.0,x),(0.0,1.0,0.0,y),
                (0.0,0.0,1.0,z),(0.0,0.0,0.0,1.0))
    fun scaleM (x,y,z) =
      fromRows ((x,0.0,0.0,0.0),(0.0,y,0.0,0.0),
                (0.0,0.0,z,0.0),(0.0,0.0,0.0,1.0))

    fun rotateUnit (angle, (ax,ay,az)) =
      let
        val c = Math.cos angle
        val s = Math.sin angle
        val t = 1.0 - c
      in
        fromRows
          (( t*ax*ax + c,      t*ax*ay - s*az,  t*ax*az + s*ay,  0.0),
           ( t*ax*ay + s*az,   t*ay*ay + c,     t*ay*az - s*ax,  0.0),
           ( t*ax*az - s*ay,   t*ay*az + s*ax,  t*az*az + c,     0.0),
           ( 0.0,              0.0,             0.0,             1.0))
      end
    fun rotate (angle, axis) =
      if Vec3.equal (axis, Vec3.zero) then id
      else rotateUnit (angle, Vec3.normalize axis)
    fun rotateX a = rotate (a, (1.0,0.0,0.0))
    fun rotateY a = rotate (a, (0.0,1.0,0.0))
    fun rotateZ a = rotate (a, (0.0,0.0,1.0))

    (* Build a Mat4 from a function giving each column-major element by index.
       Routing every builder through this single, separately-compiled function
       (rather than inlining a 16-wide tuple + Vector.fromList at each call
       site) keeps Poly/ML's native codegen from exhausting its registers
       ("asGenReg"/"asFPReg raised while compiling") on older x86-64 builds. *)
    fun build (f : int -> real) : t = Vector.tabulate (16, f)

    fun perspective {fovy, aspect, near, far} =
      let
        val ft = 1.0 / Math.tan (fovy / 2.0)
        val nf = 1.0 / (near - far)
        val a = Array.array (16, 0.0)
        val () = Array.update (a, 0, ft / aspect)
        val () = Array.update (a, 5, ft)
        val () = Array.update (a, 10, (far + near) * nf)
        val () = Array.update (a, 11, ~1.0)
        val () = Array.update (a, 14, 2.0 * far * near * nf)
      in
        build (fn k => Array.sub (a, k))
      end

    fun ortho {left, right, bottom, top, near, far} =
      let
        val rl = 1.0 / (right - left)
        val tb = 1.0 / (top - bottom)
        val fn_ = 1.0 / (far - near)
        val a = Array.array (16, 0.0)
        val () = Array.update (a, 0, 2.0 * rl)
        val () = Array.update (a, 5, 2.0 * tb)
        val () = Array.update (a, 10, ~2.0 * fn_)
        val () = Array.update (a, 12, ~(right + left) * rl)
        val () = Array.update (a, 13, ~(top + bottom) * tb)
        val () = Array.update (a, 14, ~(far + near) * fn_)
        val () = Array.update (a, 15, 1.0)
      in
        build (fn k => Array.sub (a, k))
      end

    fun frustum {left, right, bottom, top, near, far} =
      let
        val rl = 1.0 / (right - left)
        val tb = 1.0 / (top - bottom)
        val fn_ = 1.0 / (far - near)
        val a = Array.array (16, 0.0)
        val () = Array.update (a, 0, 2.0 * near * rl)
        val () = Array.update (a, 5, 2.0 * near * tb)
        val () = Array.update (a, 8, (right + left) * rl)
        val () = Array.update (a, 9, (top + bottom) * tb)
        val () = Array.update (a, 10, ~(far + near) * fn_)
        val () = Array.update (a, 11, ~1.0)
        val () = Array.update (a, 14, ~2.0 * far * near * fn_)
      in
        build (fn k => Array.sub (a, k))
      end

    (* The world axis least aligned with a unit vector. *)
    fun awayFrom (x, y, z) =
      let val (ax, ay, az) = (Real.abs x, Real.abs y, Real.abs z)
      in if ax <= ay andalso ax <= az then (1.0, 0.0, 0.0)
         else if ay <= az then (0.0, 1.0, 0.0)
         else (0.0, 0.0, 1.0) end

    (* The up vector to use with the unit view direction f. If `up` is nearly
       parallel to f, `side` still points the right way but rounding tilts it
       towards f; the vector at right angles to both does not have that problem.
       Closer still, `side` is mostly rounding error and means nothing. *)
    fun usableUp (f, up) =
      let
        val side = Vec3.cross (f, Vec3.normalize up)
        val sine = Vec3.length side
      in
        if sine <= 1E~13 then awayFrom f
        else if sine <= 1E~8 then Vec3.cross (Vec3.normalize side, f)
        else up
      end

    fun lookAt {eye, center, up} =
      let
        val toCenter = Vec3.sub (center, eye)
        val f = if Vec3.equal (toCenter, Vec3.zero) then (0.0, 0.0, ~1.0)
                else Vec3.normalize toCenter              (* forward *)
        val up = usableUp (f, up)
        val s = Vec3.normalize (Vec3.cross (f, up))       (* right *)
        val u = Vec3.cross (s, f)                         (* true up *)
        val (sx,sy,sz) = s
        val (ux,uy,uz) = u
        val (fx,fy,fz) = f
        (* Build the 16 entries one at a time through a mutable array so they
           are never all simultaneously live; this avoids Poly/ML's native
           codegen FP-register exhaustion ("asFPReg raised while compiling"). *)
        val b = Array.array (16, 0.0)
        fun set (i, v) = Array.update (b, i, v)
        val () = set (0, sx)  val () = set (1, sy)  val () = set (2, sz)
        val () = set (3, ~(Vec3.dot (s, eye)))
        val () = set (4, ux)  val () = set (5, uy)  val () = set (6, uz)
        val () = set (7, ~(Vec3.dot (u, eye)))
        val () = set (8, ~fx) val () = set (9, ~fy) val () = set (10, ~fz)
        val () = set (11, Vec3.dot (f, eye))
        val () = set (12, 0.0) val () = set (13, 0.0)
        val () = set (14, 0.0) val () = set (15, 1.0)
        fun g (r, c) = Array.sub (b, r*4 + c)
      in
        fromRows ((g(0,0),g(0,1),g(0,2),g(0,3)),
                  (g(1,0),g(1,1),g(1,2),g(1,3)),
                  (g(2,0),g(2,1),g(2,2),g(2,3)),
                  (g(3,0),g(3,1),g(3,2),g(3,3)))
      end

    fun equal (a, b) =
      ListPair.allEq (fn (p,q) => Real.== (p,q)) (toList a, toList b)
    fun approx eps (a, b) =
      ListPair.all (fn (p,q) => Real.abs (p-q) <= eps) (toList a, toList b)
    fun toString m = matToString ("Mat4", toList m)

    fun fromListOpt xs =
      if List.length xs = 16 then SOME (Vector.fromList xs) else NONE

    fun get (m, r, c) : real =
      if r < 0 orelse r > 3 orelse c < 0 orelse c > 3 then raise Subscript
      else idx (m, r, c)
    fun row (m, r) : Vec4.t = (get (m,r,0), get (m,r,1), get (m,r,2), get (m,r,3))
    fun col (m, c) : Vec4.t = (get (m,0,c), get (m,1,c), get (m,2,c), get (m,3,c))
    fun trace m : real = idx (m,0,0) + idx (m,1,1) + idx (m,2,2) + idx (m,3,3)
    fun outerProduct (c : Vec4.t, r : Vec4.t) =
      let
        val cv = Vector.fromList (Vec4.toList c)
        val rv = Vector.fromList (Vec4.toList r)
      in
        build (fn k => Vector.sub (cv, k mod 4) * Vector.sub (rv, k div 4))
      end

    (* Build from (index, value) pairs of column-major elements; the rest are
       zero. Like `build`, this keeps each projection builder tiny. *)
    fun sparse entries : t =
      let val a = Array.array (16, 0.0)
      in List.app (fn (i, v) => Array.update (a, i, v)) entries
       ; build (fn k => Array.sub (a, k)) end

    fun toMat3 m : Mat3.t =
      (idx (m,0,0), idx (m,1,0), idx (m,2,0),
       idx (m,0,1), idx (m,1,1), idx (m,2,1),
       idx (m,0,2), idx (m,1,2), idx (m,2,2))
    fun fromMat3 ((a,b,c,d,e,f,g,h,i) : Mat3.t) : t =
      Vector.fromList [a,b,c,0.0, d,e,f,0.0, g,h,i,0.0, 0.0,0.0,0.0,1.0]

    (* The matrix that transforms normals: the inverse transpose of the
       upper-left 3x3. *)
    fun normalMatrix m : Mat3.t option =
      case Mat3.inverse (toMat3 m) of
        SOME (inv as (a,b,c,d,e,f,g,h,i)) =>
          if finite3 (a,b,c) andalso finite3 (d,e,f) andalso finite3 (g,h,i)
          then SOME (Mat3.transpose inv) else NONE
      | NONE => NONE

    (* [ A t ; 0 1 ]^-1 = [ A^-1  -A^-1 t ; 0 1 ] *)
    fun inverseAffine m : t option =
      if not (Vec4.equal (row (m, 3), (0.0, 0.0, 0.0, 1.0))) then NONE
      else
        case Mat3.inverse (toMat3 m) of
          NONE => NONE
        | SOME inv =>
            let
              val (tx, ty, tz) =
                Mat3.mulV (inv, (idx (m,0,3), idx (m,1,3), idx (m,2,3)))
              val (a,b,c,d,e,f,g,h,i) = inv
              val r = Vector.fromList
                        [a,b,c,0.0, d,e,f,0.0, g,h,i,0.0,
                         0.0 - tx, 0.0 - ty, 0.0 - tz, 1.0]
            in
              if Vector.all Real.isFinite r then SOME r else NONE
            end

    fun shear {xy, xz, yx, yz, zx, zy} =
      fromRows ((1.0, xy,  xz,  0.0),
                (yx,  1.0, yz,  0.0),
                (zx,  zy,  1.0, 0.0),
                (0.0, 0.0, 0.0, 1.0))

    fun transformPointOpt (m, (x,y,z)) : Vec3.t option =
      let val (rx,ry,rz,rw) = mulV (m, (x,y,z,1.0))
        val r = (rx/rw, ry/rw, rz/rw)
      in if canDivide (Real.abs rw) andalso finite3 r then SOME r
         else NONE end

    (* --- clip-space and handedness variants ---
       Each is the OpenGL matrix (`perspective`/`ortho`/`frustum` above) with
       its depth row re-derived: ZO maps the near and far planes to 0 and 1
       instead of ~1 and 1; LH takes an eye space that looks down +z. *)
    fun perspectiveZO {fovy, aspect, near, far} =
      let val ft = 1.0 / Math.tan (fovy / 2.0)
      in sparse [(0, ft / aspect), (5, ft), (10, far / (near - far)),
                 (11, ~1.0), (14, far * near / (near - far))] end

    fun perspectiveLH {fovy, aspect, near, far} =
      let val ft = 1.0 / Math.tan (fovy / 2.0)
      in sparse [(0, ft / aspect), (5, ft), (10, (far + near) / (far - near)),
                 (11, 1.0), (14, 2.0 * far * near / (near - far))] end

    (* The limit of `perspective` as far -> infinity. *)
    fun infinitePerspective {fovy, aspect, near} =
      let val ft = 1.0 / Math.tan (fovy / 2.0)
      in sparse [(0, ft / aspect), (5, ft), (10, ~1.0), (11, ~1.0),
                 (14, ~2.0 * near)] end

    (* `perspective` given a vertical field of view and the viewport size. *)
    fun perspectiveFov {fov, width, height, near, far} =
      let val h = Math.cos (fov / 2.0) / Math.sin (fov / 2.0)
      in sparse [(0, h * height / width), (5, h),
                 (10, (far + near) / (near - far)), (11, ~1.0),
                 (14, 2.0 * far * near / (near - far))] end

    fun orthoWith (zz, tz) {left, right, bottom, top} =
      sparse [(0, 2.0 / (right - left)), (5, 2.0 / (top - bottom)), (10, zz),
              (12, (right + left) / (left - right)),
              (13, (top + bottom) / (bottom - top)), (14, tz), (15, 1.0)]

    fun orthoZO {left, right, bottom, top, near, far} =
      orthoWith (1.0 / (near - far), near / (near - far))
        {left = left, right = right, bottom = bottom, top = top}

    fun orthoLH {left, right, bottom, top, near, far} =
      orthoWith (2.0 / (far - near), (far + near) / (near - far))
        {left = left, right = right, bottom = bottom, top = top}

    (* `gluOrtho2D`: `ortho` with near = ~1 and far = 1. *)
    fun ortho2D r = orthoWith (~1.0, 0.0) r

    fun frustumZO {left, right, bottom, top, near, far} =
      sparse [(0, 2.0 * near / (right - left)), (5, 2.0 * near / (top - bottom)),
              (8, (right + left) / (right - left)),
              (9, (top + bottom) / (top - bottom)),
              (10, far / (near - far)), (11, ~1.0),
              (14, far * near / (near - far))]

    (* `gluPickMatrix`: maps the delta-sized window rectangle centred on
       `center` to the whole of clip space. *)
    fun pickMatrix {center = (cx, cy) : Vec2.t, delta = (dx, dy) : Vec2.t,
                    viewport = {x, y, width, height}} =
      if dx > 0.0 andalso dy > 0.0 then
        mul (translate ((width - 2.0 * (cx - x)) / dx,
                        (height - 2.0 * (cy - y)) / dy, 0.0),
             scaleM (width / dx, height / dy, 1.0))
      else id

    fun lookAtOpt (args as {eye, center, up}) =
      let
        (* eye = center needs no test of its own: `normalize` of the zero
           vector is the zero vector, so the sine below is 0 *)
        val f = Vec3.normalize (Vec3.sub (center, eye))
        val sine = Vec3.length (Vec3.cross (f, Vec3.normalize up))
      in
        (* the same limit below which `lookAt` replaces `up`; the negated
           test also rejects NaN *)
        if sine > 1E~13 then
          let val m = lookAt args
          in if Vector.all Real.isFinite m then SOME m else NONE end
        else NONE
      end

    (* In a left-handed world the camera's right is cross (up, f) and it looks
       down +z, so the x and z rows of the right-handed matrix change sign. *)
    fun lookAtLH args =
      let val m = lookAt args
      in build (fn k => if k mod 4 = 0 orelse k mod 4 = 2
                        then 0.0 - Vector.sub (m, k)
                        else Vector.sub (m, k))
      end
  end

  structure Quat =
  struct
    (* (w, x, y, z) *)
    type t = real * real * real * real
    fun quat p = p
    val id = (1.0, 0.0, 0.0, 0.0)
    fun w (a,_,_,_) = a
    fun x (_,b,_,_) = b
    fun y (_,_,c,_) = c
    fun z (_,_,_,d) = d
    fun toList (a,b,c,d) = [a,b,c,d]

    fun fromAxisAngle (axis, angle) =
      if Vec3.equal (axis, Vec3.zero) then id
      else
        let
          val (ax,ay,az) = Vec3.normalize axis
          val half = angle / 2.0
          val s = Math.sin half
        in
          (Math.cos half, ax*s, ay*s, az*s)
        end

    fun add ((a,b,c,d),(e,f,g,h)) : t = (a+e, b+f, c+g, d+h)
    fun scale (s,(a,b,c,d)) : t = (s*a, s*b, s*c, s*d)

    (* Hamilton product *)
    fun mul ((w1,x1,y1,z1),(w2,x2,y2,z2)) : t =
      (w1*w2 - x1*x2 - y1*y2 - z1*z2,
       w1*x2 + x1*w2 + y1*z2 - z1*y2,
       w1*y2 - x1*z2 + y1*w2 + z1*x2,
       w1*z2 + x1*y2 - y1*x2 + z1*w2)

    fun conj (a,b,c,d) : t = (a, ~b, ~c, ~d)
    fun dot ((a,b,c,d),(e,f,g,h)) : real = a*e + b*f + c*g + d*h
    fun length (q : t) = Vec4.length q
    fun normalize q =
      if Vec4.equal (q, Vec4.zero) then id else Vec4.normalize q

    fun rotateV (q, (vx,vy,vz)) =
      let
        val q = normalize q
        val (_, rx, ry, rz) = mul (mul (q, (0.0, vx, vy, vz)), conj q)
      in
        (rx, ry, rz)
      end

    fun sub (a, b) = add (a, scale (~1.0, b))

    (* Factored out so the trig/coefficient computation compiles as its own
       code unit; folding it inline pushes Poly/ML's native codegen over its
       FP-register budget ("asFPReg raised while compiling"). *)
    fun slerpCoeffs (d, t) =
      let
        val theta0 = Math.acos (clamp (d, ~1.0, 1.0))
        val theta = theta0 * t
        val sinTheta0 = Math.sin theta0
        val s2 = Math.sin theta / sinTheta0
        val s1 = Math.cos theta - d * s2
      in
        (s1, s2)
      end

    (* The blend is its own top-level function (not inlined into slerp) and
       writes through a mutable array, so neither slerp nor the blend holds the
       full set of quaternion component reals live at once. This avoids
       Poly/ML's native-codegen register exhaustion
       ("asGenReg"/"asFPReg raised while compiling") on older x86-64 builds. *)
    fun blend (c1, c2, (w1,x1,y1,z1), (w2,x2,y2,z2)) : t =
      let
        val r = Array.array (4, 0.0)
        val () = Array.update (r, 0, c1*w1 + c2*w2)
        val () = Array.update (r, 1, c1*x1 + c2*x2)
        val () = Array.update (r, 2, c1*y1 + c2*y2)
        val () = Array.update (r, 3, c1*z1 + c2*z2)
      in
        (Array.sub (r,0), Array.sub (r,1), Array.sub (r,2), Array.sub (r,3))
      end

    fun slerp (q1, q2, t) =
      let
        val d0 = dot (q1, q2)
        (* take shorter arc *)
        val (q2, d) = if d0 < 0.0 then (scale (~1.0, q2), ~d0) else (q2, d0)
        val near = d > 0.9995
        val (c1, c2) =
          if near then (1.0 - t, t)  (* nearly parallel: linear *)
          else slerpCoeffs (d, t)
        val res = blend (c1, c2, q1, q2)
      in
        (* The linear branch must be renormalised; the slerp branch is already
           unit-length up to rounding but normalising is harmless. *)
        if near then normalize res else res
      end

    fun toMat4 q =
      let
        val (qw,qx,qy,qz) = normalize q
        (* Build the rotation matrix one entry at a time through a mutable
           array so the many products are never all simultaneously live; this
           avoids Poly/ML's native-codegen register exhaustion
           ("asFPReg"/"getAllocatedGenReg raised while compiling"). *)
        val xx = qx*qx val yy = qy*qy val zz = qz*qz
        val xy = qx*qy val xz = qx*qz val yz = qy*qz
        val wx = qw*qx val wy = qw*qy val wz = qw*qz
        val b = Array.array (16, 0.0)
        fun set (i, v) = Array.update (b, i, v)
        val () = set (0, 1.0 - 2.0*(yy+zz))
        val () = set (1, 2.0*(xy - wz))
        val () = set (2, 2.0*(xz + wy))
        val () = set (4, 2.0*(xy + wz))
        val () = set (5, 1.0 - 2.0*(xx+zz))
        val () = set (6, 2.0*(yz - wx))
        val () = set (8, 2.0*(xz - wy))
        val () = set (9, 2.0*(yz + wx))
        val () = set (10, 1.0 - 2.0*(xx+yy))
        val () = set (15, 1.0)
        fun g (r, c) = Array.sub (b, r*4 + c)
      in
        Mat4.fromRows ((g(0,0),g(0,1),g(0,2),g(0,3)),
                       (g(1,0),g(1,1),g(1,2),g(1,3)),
                       (g(2,0),g(2,1),g(2,2),g(2,3)),
                       (g(3,0),g(3,1),g(3,2),g(3,3)))
      end

    fun fromMat3 m =
      let
        val e = Mat3.toList m
        (* column-major (m00,m10,m20, m01,m11,m21, m02,m12,m22) *)
        fun el (r, c) = List.nth (e, c*3 + r)
        val tr = el(0,0) + el(1,1) + el(2,2)
      in
        if tr > 0.0 then
          let
            val s = Math.sqrt (tr + 1.0) * 2.0   (* s = 4*qw *)
          in
            (0.25*s,
             (el(2,1) - el(1,2)) / s,
             (el(0,2) - el(2,0)) / s,
             (el(1,0) - el(0,1)) / s)
          end
        else if el(0,0) > el(1,1) andalso el(0,0) > el(2,2) then
          let val s = Math.sqrt (1.0 + el(0,0) - el(1,1) - el(2,2)) * 2.0
          in ((el(2,1) - el(1,2)) / s, 0.25*s,
              (el(0,1) + el(1,0)) / s, (el(0,2) + el(2,0)) / s) end
        else if el(1,1) > el(2,2) then
          let val s = Math.sqrt (1.0 + el(1,1) - el(0,0) - el(2,2)) * 2.0
          in ((el(0,2) - el(2,0)) / s, (el(0,1) + el(1,0)) / s,
              0.25*s, (el(1,2) + el(2,1)) / s) end
        else
          let val s = Math.sqrt (1.0 + el(2,2) - el(0,0) - el(1,1)) * 2.0
          in ((el(1,0) - el(0,1)) / s, (el(0,2) + el(2,0)) / s,
              (el(1,2) + el(2,1)) / s, 0.25*s) end
      end

    fun equal ((a,b,c,d),(e,f,g,h)) =
      Real.== (a,e) andalso Real.== (b,f) andalso Real.== (c,g)
      andalso Real.== (d,h)
    fun approx eps ((a,b,c,d),(e,f,g,h)) =
      Real.abs (a-e) <= eps andalso Real.abs (b-f) <= eps
      andalso Real.abs (c-g) <= eps andalso Real.abs (d-h) <= eps
    fun toString (a,b,c,d) =
      "Quat(" ^ rstr a ^ ", " ^ rstr b ^ ", " ^ rstr c ^ ", " ^ rstr d ^ ")"

    fun neg (a,b,c,d) : t = (~a, ~b, ~c, ~d)
    fun lengthSq q = dot (q, q)
    fun normalizeOpt (q : t) : t option =
      let val n = Vec4.normalize q
      in if isUnit (dot (n, n)) then SOME n else NONE end

    (* conj q / |q|^2, computed as conj (q / |q|) / |q| so that neither very
       large nor very small quaternions overflow on the way. *)
    fun inverse q =
      case normalizeOpt q of
        NONE => NONE
      | SOME n =>
          let val len = length q
            val r = scale (1.0 / len, conj n)
          in if canDivide len andalso finite4 r then SOME r else NONE end

    fun toMat3 q = Mat4.toMat3 (toMat4 q)
    fun fromMat4 m = fromMat3 (Mat4.toMat3 m)

    fun vecPart ((_,b,c,d) : t) : Vec3.t = (b, c, d)
    (* In [0, 2 pi]: q and ~q are the same rotation but report angles that
       add up to 2 pi, about opposite axes. *)
    fun angle q =
      let val n = normalize q
      in 2.0 * Math.atan2 (Vec3.length (vecPart n), w n) end
    fun axis q =
      case Vec3.normalizeOpt (vecPart (normalize q)) of
        SOME a => a
      | NONE => (0.0, 0.0, 1.0)
    fun toAxisAngle q = (axis q, angle q)

    fun nlerp (q1, q2, t) =
      let val q2 = if dot (q1, q2) < 0.0 then neg q2 else q2
      in normalize (Vec4.lerp (q1, q2, t)) end

    (* Shortest arc between unit vectors a and b with a.b > ~1: the quaternion
       (1 + a.b, a x b), normalised. *)
    fun arc (a, b) : t =
      let
        val r = Array.array (4, 0.0)
        val () = Array.update (r, 0, 1.0 + Vec3.dot (a, b))
        val (cx, cy, cz) = Vec3.cross (a, b)
        val () = Array.update (r, 1, cx)
        val () = Array.update (r, 2, cy)
        val () = Array.update (r, 3, cz)
      in
        normalize (Array.sub (r,0), Array.sub (r,1), Array.sub (r,2), Array.sub (r,3))
      end

    (* q * (0, p): q after a half turn about the unit axis p. The product is
       written out and passed through an array, like `blend` above, because
       inlining `arc` and `mul` into `fromTo` overflows Poly/ML's FP registers
       ("asFPReg raised while compiling"). *)
    fun afterHalfTurn ((qw,qx,qy,qz) : t, (px,py,pz) : Vec3.t) : t =
      let
        val r = Array.array (4, 0.0)
        val () = Array.update (r, 0, ~(qx*px) - qy*py - qz*pz)
        val () = Array.update (r, 1, qw*px + qy*pz - qz*py)
        val () = Array.update (r, 2, qw*py - qx*pz + qz*px)
        val () = Array.update (r, 3, qw*pz + qx*py - qy*px)
      in
        (Array.sub (r,0), Array.sub (r,1), Array.sub (r,2), Array.sub (r,3))
      end

    (* (Nearly) opposite unit vectors: `arc` would divide two tiny numbers.
       Turn a half turn about an axis p at right angles to a, which gives ~a
       exactly, then take the short arc from ~a to b. With p along a x b the
       two steps turn about the same axis, so together they are the shortest
       arc: a turn of pi - (pi - angle) about a x b. The cross product of
       nearly opposite vectors is tiny and no longer exactly at right angles
       to a, so its component along a is removed first; what matters for
       landing on b is that p is at right angles to a, and that holds to
       rounding however poorly the direction of a x b is resolved. Only when
       nothing is left of it (exactly opposite vectors, where every
       perpendicular axis gives a shortest arc) is an arbitrary one used. *)
    fun perpendicular a : Vec3.t =
      Vec3.normalize (Vec3.cross (Mat4.awayFrom a, a))
    fun halfTurnAxis (a, b) : Vec3.t =
      let
        val c = Vec3.cross (a, b)
        val c' = Vec3.sub (c, Vec3.scale (Vec3.dot (c, a), a))
      in
        case Vec3.normalizeOpt c' of
          SOME p => p
        | NONE => perpendicular a
      end
    fun arcOpposite (a, b) : t =
      afterHalfTurn (arc (Vec3.neg a, b), halfTurnAxis (a, b))

    fun fromTo (a, b) =
      case (Vec3.normalizeOpt a, Vec3.normalizeOpt b) of
        (SOME a, SOME b) =>
          (* past 120 degrees the two-step form is the better conditioned *)
          if Vec3.dot (a, b) > ~0.5 then arc (a, b)
          else arcOpposite (a, b)
      | _ => id

    (* The rotation taking ~z to `forward` and +y towards `up`: the inverse of
       the rotation part of `Mat4.lookAt`. *)
    fun lookRotation {forward, up} =
      case Vec3.normalizeOpt forward of
        NONE => id
      | SOME f =>
          let
            val s = Vec3.normalize (Vec3.cross (f, Mat4.usableUp (f, up)))
            val u = Vec3.cross (s, f)
          in
            normalize (fromMat3 (Mat3.fromCols (s, u, Vec3.neg f)))
          end
  end

  (* gluProject: obj -> clip via proj*model, perspective divide to NDC, then
     the viewport map. Window z (depth) lands in [0, 1]. *)
  fun project {obj, model, proj, viewport} =
    let
      val {x = vx, y = vy, width, height} = viewport
      val (ox, oy, oz) = obj
      val (cx, cy, cz, cw) =
        Mat4.mulV (Mat4.mul (proj, model), (ox, oy, oz, 1.0))
    in
      if Real.== (cw, 0.0) then Vec3.zero
      else
        let
          val nx = cx / cw
          val ny = cy / cw
          val nz = cz / cw
        in
          (vx + width  * (nx + 1.0) / 2.0,
           vy + height * (ny + 1.0) / 2.0,
           (nz + 1.0) / 2.0)
        end
    end

  (* gluUnProject: invert the viewport map to NDC, then apply the inverse of
     proj*model and the perspective divide. *)
  fun unproject {win, model, proj, viewport} =
    let
      val {x = vx, y = vy, width, height} = viewport
      val (wx, wy, wz) = win
    in
      case Mat4.inverse (Mat4.mul (proj, model)) of
        NONE => Vec3.zero
      | SOME inv =>
          let
            val nx = 2.0 * (wx - vx) / width - 1.0
            val ny = 2.0 * (wy - vy) / height - 1.0
            val nz = 2.0 * wz - 1.0
            val (rx, ry, rz, rw) = Mat4.mulV (inv, (nx, ny, nz, 1.0))
          in
            if Real.== (rw, 0.0) then Vec3.zero
            else (rx / rw, ry / rw, rz / rw)
          end
    end
  (* --- option-returning and [0, 1]-depth forms of project/unproject --- *)

  type viewport = { x : real, y : real, width : real, height : real }

  (* clip coordinates -> window coordinates; `zo` says clip z is already a
     [0, 1] depth *)
  fun clipToWindow zo ({x = vx, y = vy, width, height} : viewport,
                       (cx, cy, cz, cw)) : Vec3.t option =
    if canDivide (Real.abs cw) then
      let
        val nx = cx / cw
        val ny = cy / cw
        val nz = cz / cw
        val r = (vx + width  * (nx + 1.0) / 2.0,
                 vy + height * (ny + 1.0) / 2.0,
                 if zo then nz else (nz + 1.0) / 2.0)
      in
        if finite3 r then SOME r else NONE
      end
    else NONE

  fun windowToNdc zo ({x = vx, y = vy, width, height} : viewport,
                      (wx, wy, wz) : Vec3.t) : Vec4.t =
    (2.0 * (wx - vx) / width - 1.0,
     2.0 * (wy - vy) / height - 1.0,
     if zo then wz else 2.0 * wz - 1.0,
     1.0)

  fun projectGen zo {obj = (ox, oy, oz), model, proj, viewport} =
    clipToWindow zo
      (viewport, Mat4.mulV (Mat4.mul (proj, model), (ox, oy, oz, 1.0)))

  fun unprojectWithGen zo inv {win, viewport} =
    let val (rx, ry, rz, rw) = Mat4.mulV (inv, windowToNdc zo (viewport, win))
      val r = (rx / rw, ry / rw, rz / rw)
    in if canDivide (Real.abs rw) andalso finite3 r then SOME r
       else NONE end

  fun unprojectGen zo {win, model, proj, viewport} =
    case Mat4.inverse (Mat4.mul (proj, model)) of
      NONE => NONE
    | SOME inv => unprojectWithGen zo inv {win = win, viewport = viewport}

  fun projectOpt a = projectGen false a
  fun projectZO a = projectGen true a
  fun unprojectOpt a = unprojectGen false a
  fun unprojectZO a = unprojectGen true a
  fun unprojectWith inv a = unprojectWithGen false inv a
  fun unprojectWithZO inv a = unprojectWithGen true inv a
end
