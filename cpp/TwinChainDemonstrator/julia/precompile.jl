using JuliaTestPkg
JuliaTestPkg.printint(Int32(42))
JuliaTestPkg.mean_of_two(Int32(1), Int32(2))
JuliaTestPkg.struct_test(JuliaTestPkg.MyStruct(10, 3.14))

hist   = [JuliaTestPkg.InfectionTuple(Cint(0), JuliaTestPkg.InfectionState.Exposed)]
agents = [JuliaTestPkg.PersonData(0, 0, JuliaTestPkg.ActivityType.Home, pointer(hist), Csize_t(1)), JuliaTestPkg.PersonData(1, 0, JuliaTestPkg.ActivityType.Hospital, Ptr{JuliaTestPkg.InfectionTuple}(C_NULL), Csize_t(0))]

JuliaTestPkg.hospital_model(pointer(agents), Csize_t(2), Cdouble(20.0),)
