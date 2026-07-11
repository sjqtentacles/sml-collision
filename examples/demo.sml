(* demo.sml - overlap tests, a collision manifold, and a spatial-hash grid
   query over a couple of AABBs and circles. Deterministic: fixed inputs and
   fixed-digit real formatting, identical output on every run and both
   compilers. *)

structure C = Collision
structure V = C.Glm.Vec2

fun fmtR x =
  let val x = if Real.== (x, 0.0) then 0.0 else x
  in Real.fmt (StringCvt.FIX (SOME 3)) x end

fun fmtV v = "(" ^ fmtR (V.x v) ^ ", " ^ fmtR (V.y v) ^ ")"

fun fmtIds ids = "[" ^ String.concatWith "," (List.map Int.toString ids) ^ "]"

val () = print "Overlap tests:\n"

val circleA = C.Circle { center = V.v (0.0, 0.0), radius = 2.0 }
val circleB = C.Circle { center = V.v (3.0, 0.0), radius = 1.5 }
val () = print ("  circle r=2 at origin vs circle r=1.5 at (3,0): "
                ^ Bool.toString (C.overlap circleA circleB) ^ "\n")

val box = C.AABB { min = V.v (0.0, 0.0), max = V.v (4.0, 4.0) }
val circleC = C.Circle { center = V.v (5.0, 2.0), radius = 1.5 }
val () = print ("  AABB [0,0]-[4,4] vs circle r=1.5 at (5,2): "
                ^ Bool.toString (C.overlap box circleC) ^ "\n")

val circleD = C.Circle { center = V.v (10.0, 10.0), radius = 1.0 }
val () = print ("  AABB [0,0]-[4,4] vs distant circle r=1 at (10,10): "
                ^ Bool.toString (C.overlap box circleD) ^ "\n")

val () = print "\nCollision manifold for the overlapping circles:\n"
val manifold = valOf (C.collide circleA circleB)
val () = print ("  normal  = " ^ fmtV (#normal manifold) ^ "\n")
val () = print ("  depth   = " ^ fmtR (#depth manifold) ^ "\n")
val () = print ("  contact = " ^ fmtV (hd (#contacts manifold)) ^ "\n")

val () = print "\nSpatial hash grid (cell size 2.0):\n"
val grid0 = C.Grid.make 2.0
val grid1 = C.Grid.insert grid0 1 circleA
val grid2 = C.Grid.insert grid1 2 box
val probe = C.Circle { center = V.v (2.0, 2.0), radius = 0.5 }
val () = print ("  query near (2,2) with both shapes inserted: ids "
                ^ fmtIds (C.Grid.query grid2 probe) ^ "\n")
val grid3 = C.Grid.remove grid2 1
val () = print ("  after removing id 1, query near (2,2): ids "
                ^ fmtIds (C.Grid.query grid3 probe) ^ "\n")
