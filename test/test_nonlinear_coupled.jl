using ForwardDiff

@testset "Coupled nonlinear DSL and sums" begin
    with_test_gmsh() do
        structured_rect_mesh(n=1,order=2)
        mat=Material("body";E=10.0,ν=0.3)
        U=Field([mat];type=:VectorField,dim=2,fieldName=:u)
        Q=Field([mat];type=:ScalarField,dim=2,fieldName=:p,reducedOrder=true)
        u=vectorField(U,"body",[(x,y,z)->0.1*x, (x,y,z)->0.2*y, 0.0])
        p=scalarField(Q,"body",(x,y,z)->0.3+x-y)
        du=vectorField(U,"body",[(x,y,z)->x+y,(x,y,z)->x-y,0.0])
        dp=scalarField(Q,"body",(x,y,z)->0.3+x+y)
        B=SymGrad(U)
        C=D(:PlaneStrain,mat)
        q=Nonlinear((e,s)->C*e+s*[1.0,1.0,0.0])
        c=Nonlinear(identity)
        β=0.15
        form(u,p)=B' ⋅ q(B(u),Q(p)) + Q ⋅ c(Div(U)(u)) - (Q ⋅ β ⋅ Q)
        Kuu=∫(B⋅C⋅B;threads=1)
        Kup=∫(Div(U)⋅Q;threads=1)
        Kpu=∫(Q⋅Div(U);threads=1)
        Kpp=-1.0*∫(Q⋅β⋅Q;threads=1)
        Kref=SystemMatrix([Kuu Kup;Kpu Kpp])
        r,K=∫(form(u,p);threads=1)
        @test r isa SystemVector
        @test K.problems == [U,Q]
        @test r.problems == [U,Q]
        @test K.A ≈ Kref.A
        @test vec(r.a) ≈ Kref.A*vcat(vec(u.a),vec(p.a))
        @test K.A ≈ K.A'

        ψ = Potential((e,s) -> dot(e,C*e)/2 + s*(e[1]+e[2]) - β*s^2/2)
        rp,Kp = ∫(ψ(B(u),Q(p));threads=:auto)
        @test rp.problems == Kp.problems == [U,Q]
        @test rp.a ≈ r.a
        @test Kp.A ≈ Kref.A

        # Nonlinear dependence on both fields, repeated arguments for U.
        s=Nonlinear((e,d,p)-> C*e + (p+p^2)*[1.0,1.0,0.0] + 0.2*d^2*e)
        g=Nonlinear((d,p)->d*(1+p))
        F(u,p)=2*(B' ⋅ s(B(u),Div(U)(u),Q(p))) + Q ⋅ g(Div(U)(u),Q(p)) - (Q⋅β⋅Q)
        r,K=∫(F(u,p);threads=1)
        rp,_=∫(F(u+1e-6*du,p+1e-6*dp);threads=1)
        rm,_=∫(F(u-1e-6*du,p-1e-6*dp);threads=1)
        @test vec((rp.a-rm.a)/(2e-6)) ≈ K.A*vcat(vec(du.a),vec(dp.a)) rtol=2e-7
        rt,Kt=∫(F(u,p);threads=:auto)
        @test rt.a ≈ r.a
        @test Kt.A ≈ K.A

        # Compound test expressions can span multiple fields.
        A=Div(U)+Id(Q)
        qtest=Nonlinear((d,p)->d+p^2)
        rcomp,Kcomp=∫(A'⋅qtest(Div(U)(u),Q(p));threads=1)
        rsep,Ksep=∫(Div(U)'⋅qtest(Div(U)(u),Q(p)) + Q⋅qtest(Div(U)(u),Q(p));threads=1)
        @test rcomp.a ≈ rsep.a
        @test Kcomp.A ≈ Ksep.A

        # A known load contributes to the residual, without changing tangent.
        load=∫(U⋅[1.0,0.0];threads=1)
        r2,K2=∫(F(u,p)-(U⋅[1.0,0.0]);threads=1)
        @test K2.A ≈ K.A
        @test r2.a ≈ r.a-vcat(load.a,zeros(size(p.a)))
        @test (r-r2).a ≈ vcat(load.a,zeros(size(p.a)))
        @test (2.0*r-r).a ≈ r.a
        @test_throws ArgumentError r+SystemVector([p,u])

        # An absent pressure trial can be bound explicitly with at.
        form_at = B'⋅Nonlinear(identity)(B(u)) + (Q⋅Q)
        @test_throws ArgumentError ∫(form_at;threads=1)
        ra,Ka=∫(form_at;at=(u,p),threads=1)
        @test Ka.problems==[U,Q]
        @test ra.a[ndofs(U)+1:end,:] ≈ (∫(Q⋅Q;threads=1)*p).a
        @test_throws ArgumentError ∫(F(u,p);at=(u,p+dp),threads=1)

        # A test-only field creates the appropriate rectangular block.
        rc,Kc=∫(Q⋅c(Div(U)(u));threads=1)
        @test Kc.problems==[Q,U]
        @test Kc.A[1:ndofs(Q),ndofs(Q)+1:end] ≈ Kpu.A
        @test norm(Kc.A[ndofs(Q)+1:end,:])==0

        # Structural cache keeps matrices independent and updates values.
        cache=NonlinearAssemblyCache()
        r1,K1=∫(F(u,p);cache,threads=1)
        @test r1.a ≈ r.a
        @test K1.A ≈ K.A
        K1.A.nzval .= 0
        r3,K3=∫(F(u,p);cache,threads=1)
        @test r3.a ≈ r.a
        @test K3.A ≈ K.A
        r4,K4=∫(F(u+du,p+dp);cache,threads=1)
        r5,K5=∫(F(u+du,p+dp);threads=1)
        @test r4.a ≈ r5.a
        @test K4.A ≈ K5.A
        empty!(cache)
        @test isempty(cache.patterns)

        # The mixed linear limit solves with the existing reduced-order solver.
        support=[BoundaryCondition("left";field=U,ux=0.0,uy=0.0)]
        f=SystemVector([∫(U⋅[1.,0.];Γ="right",threads=1),∫(Q⋅0.;threads=1)])
        u0=vectorField(U,"body",[0.,0.,0.])
        p0=scalarField(Q,"body",0.0)
        r0,K0=∫(form(u0,p0);threads=1)
        us,ps=solveField(K0,f-r0;support)
        rsol,Ksol=∫(form(us,ps);threads=1)
        prepared=LowLevelFEM.prepare_multifield_system(Ksol,f-rsol,support)
        @test norm(prepared.B) < 1e-9
    end

    with_test_gmsh() do
        structured_rect_mesh(n=1,order=1)
        T=Field([Material("body")];type=:ScalarField,dim=2)
        t=scalarField(T,"body",(x,y,z)->1+x+y)
        q=Nonlinear(x->x^2)
        a=T⋅q(T(t))
        r,K=∫(a+a-0.5*a+(Grad(T)⋅Grad(T))-(T⋅2.0);threads=1)
        r1,K1=∫(a;threads=1)
        Klinear=∫(Grad(T)⋅Grad(T);threads=1)
        f=∫(T⋅2.0;threads=1)
        @test r.a ≈ 1.5*r1.a+(Klinear*t).a-f.a
        @test K.A ≈ 1.5*K1.A+Klinear.A
        # Coefficient weight composition.
        w=ScalarField(T,"body",(x,y,z)->1+x)
        rw,Kw=∫(w*a;weight=2.0,threads=1)
        rw0,Kw0=∫(a;weight=2.0*w,threads=1)
        @test rw.a ≈ rw0.a
        @test Kw.A ≈ Kw0.A
    end
end
