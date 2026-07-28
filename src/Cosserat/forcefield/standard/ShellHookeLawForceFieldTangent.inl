	void addForceOnly(AssemblyResult &result, const double weight, const std::vector<int> &active, const Cache &cache) const
	{
		const Eigen::VectorXd fLocal = weight * cache.Bpcs.transpose() * cache.S;
		for (Eigen::Index i = 0; i < fLocal.size(); ++i)
			result.force[active[static_cast<std::size_t>(i)]] += fLocal[i];
	}

	void addBaseVector(AssemblyResult &result,
					   const unsigned int rod,
					   const Eigen::Ref<const Eigen::VectorXd> local) const
	{
		const Eigen::Index base = static_cast<Eigen::Index>(rod) * 6;
		if (!result.hasBaseTerms || local.size() < 6 || base + 6 > result.baseForce.size())
			return;
		result.baseForce.segment(base, 6).noalias() += local.segment(0, 6);
	}

	void addBaseMatrixBlock(MatXd &target,
							const unsigned int rowRod,
							const unsigned int colRod,
							const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index row = static_cast<Eigen::Index>(rowRod) * 6;
		const Eigen::Index col = static_cast<Eigen::Index>(colRod) * 6;
		if (block.rows() != 6 || block.cols() != 6
			|| row + 6 > target.rows() || col + 6 > target.cols())
			return;
		target.block(row, col, 6, 6).noalias() += block;
	}

	void addQBaseMatrixBlock(MatXd &target,
							 const unsigned int qRod,
							 const unsigned int baseRod,
							 const Eigen::Index qRows,
							 const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index qBase = static_cast<Eigen::Index>(qRod) * rodDofCount();
		const Eigen::Index bBase = static_cast<Eigen::Index>(baseRod) * 6;
		if (block.rows() != qRows || block.cols() != 6
			|| qRows < 0
			|| qBase + qRows > target.rows()
			|| bBase + 6 > target.cols())
			return;
		target.block(qBase, bBase, qRows, 6).noalias() += block;
	}

	void addBaseQMatrixBlock(MatXd &target,
							 const unsigned int baseRod,
							 const unsigned int qRod,
							 const Eigen::Index qRows,
							 const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index bBase = static_cast<Eigen::Index>(baseRod) * 6;
		const Eigen::Index qBase = static_cast<Eigen::Index>(qRod) * rodDofCount();
		if (block.rows() != 6 || block.cols() != qRows
			|| qRows < 0
			|| bBase + 6 > target.rows()
			|| qBase + qRows > target.cols())
			return;
		target.block(bBase, qBase, 6, qRows).noalias() += block;
	}

		void addBaseForceOnly(AssemblyResult &result,
							  const double weight,
							  const StripAssemblyContext &context,
							  const ShellState &state,
							  const std::vector<Transform> &bases,
							  const Vec12d &S) const
	{
		SOFA_UNUSED(context);
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseAnalytic(state, bases);
		const Eigen::VectorXd fBase = weight * Bbase.transpose() * S;
		addBaseVector(result, state.leftRod, fBase.segment(0, 6));
		addBaseVector(result, state.rightRod, fBase.segment(6, 6));
	}

		void addBaseForceAndTangent(AssemblyResult &result,
									const double weight,
									const StripAssemblyContext &context,
									const Cache &cache,
									const ShellState &state,
									const std::vector<Transform> &bases,
									const Mat12d &materialH) const
	{
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseAnalytic(state, bases);
		const Eigen::VectorXd fBase = weight * Bbase.transpose() * cache.S;
		addBaseVector(result, state.leftRod, fBase.segment(0, 6));
		addBaseVector(result, state.rightRod, fBase.segment(6, 6));

		if (result.baseTangent.size() == 0 || result.qBaseTangent.size() == 0 || result.baseQTangent.size() == 0)
			return;

		const Mat12x HBbase = materialH * Bbase;
		const MatXd Kbb = weight * Bbase.transpose() * HBbase;
		addBaseMatrixBlock(result.baseTangent, state.leftRod, state.leftRod, Kbb.block(0, 0, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.leftRod, state.rightRod, Kbb.block(0, 6, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.rightRod, state.leftRod, Kbb.block(6, 0, 6, 6));
		addBaseMatrixBlock(result.baseTangent, state.rightRod, state.rightRod, Kbb.block(6, 6, 6, 6));

		const Eigen::Index p = cache.compactRows;
		if (p <= 0 || cache.Bpcs.cols() != 2 * p)
			return;
		const MatXd Kqb = weight * cache.Bpcs.transpose() * HBbase;
		addQBaseMatrixBlock(result.qBaseTangent, context.leftRod, state.leftRod, p, Kqb.block(0, 0, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.leftRod, state.rightRod, p, Kqb.block(0, 6, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.rightRod, state.leftRod, p, Kqb.block(p, 0, p, 6));
		addQBaseMatrixBlock(result.qBaseTangent, context.rightRod, state.rightRod, p, Kqb.block(p, 6, p, 6));

		addBaseQMatrixBlock(result.baseQTangent, state.leftRod, context.leftRod, p, Kqb.block(0, 0, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.rightRod, context.leftRod, p, Kqb.block(0, 6, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.leftRod, context.rightRod, p, Kqb.block(p, 0, p, 6).transpose());
		addBaseQMatrixBlock(result.baseQTangent, state.rightRod, context.rightRod, p, Kqb.block(p, 6, p, 6).transpose());
		}

		// The base coordinates are world translations and world rotations about
		// each base centre. Convert them to body endpoint twists analytically.
		Mat12x jacobianXiBaseAnalytic(const ShellState &state,
										  const std::vector<Transform> &bases) const
		{
			Mat12x B = Mat12x::Zero(12, 12);
			if (state.leftRod >= bases.size() || state.rightRod >= bases.size()
					|| state.h <= 0.0)
				return B;
			const Mat3d R0 = state.left.g.R;
			const Mat3d R1 = state.right.g.R;
			const Vec3d r0 = state.left.g.r;
			const Vec3d r1 = state.right.g.r;
			const Vec3d k0 = state.left.xi.template segment<3>(0);
			const Vec3d G0 = state.left.xi.template segment<3>(3);
			const Vec3d k1 = state.right.xi.template segment<3>(0);
			const Vec3d G1 = state.right.xi.template segment<3>(3);

			{
				const Transform relative = multiply(inverseTransform(state.left.g), state.right.g);
				const Vec6d transverseLog = se3Log(relative);
				const Mat6d relativeInverseAdjoint = adjointSE3(inverseTransform(relative));
				const Mat6d logJacobianInverse = rightJacobianSE3(transverseLog).inverse();
				const Mat6d geodesicJacobian = rightJacobianSE3(state.lambda * transverseLog);
				const Vec6d transverseLogX = logJacobianInverse
					* (state.right.xi - relativeInverseAdjoint * state.left.xi);

				const auto fillStrictBaseColumn = [&](const Eigen::Index col,
														 const Vec6d &endpoint0,
														 const Vec6d &endpoint1) {
					const Vec6d dRelative = endpoint1 - relativeInverseAdjoint * endpoint0;
					const Vec6d dTransverseLog = logJacobianInverse * dRelative;
					const Vec6d dRelativeAdjointXi0 = Cosserat::shell::adjointExpDirectionalActionSE3(
						transverseLog, -1.0, dTransverseLog, state.left.xi);
					const Vec6d dJacobianTimesTransverseLogX = Cosserat::shell::rightJacobianDirectionalActionSE3(
						transverseLog, dTransverseLog, transverseLogX);
					const Vec6d dTransverseLogX = -logJacobianInverse * dJacobianTimesTransverseLogX
						- logJacobianInverse * dRelativeAdjointXi0;
					const Vec6d dGeodesicAdjointXi0 = Cosserat::shell::adjointExpDirectionalActionSE3(
						transverseLog, -state.lambda, dTransverseLog, state.left.xi);
					const Vec6d dGeodesicJacobianTimes = Cosserat::shell::rightJacobianDirectionalActionSE3(
						state.lambda * transverseLog,
						state.lambda * dTransverseLog,
						state.lambda * transverseLogX);
					const Vec6d dXi1Geodesic = dGeodesicAdjointXi0
						+ dGeodesicJacobianTimes
						+ geodesicJacobian * (state.lambda * dTransverseLogX);
					const Vec6d dXi2 = dTransverseLog / state.h;
					B.col(col) << dXi1Geodesic, dXi2;
				};

				for (int component = 0; component < 6; ++component) {
					const Vec3d axis = Vec3d::Unit(component % 3);
					Vec6d endpoint0 = Vec6d::Zero();
					Vec6d endpoint1 = Vec6d::Zero();
					if (component < 3) {
						endpoint0.template segment<3>(3) = R0.transpose() * axis;
						endpoint1.template segment<3>(3) = R1.transpose() * axis;
					} else {
						endpoint0.template segment<3>(0) = R0.transpose() * axis;
						endpoint0.template segment<3>(3) = R0.transpose() * axis.cross(r0 - bases[state.leftRod].r);
						endpoint1.template segment<3>(0) = R1.transpose() * axis;
						endpoint1.template segment<3>(3) = R1.transpose() * axis.cross(r1 - bases[state.rightRod].r);
					}
					fillStrictBaseColumn(component, endpoint0, Vec6d::Zero());
					fillStrictBaseColumn(6 + component, Vec6d::Zero(), endpoint1);
				}
				return B;
			}
			const Mat3d C = R0.transpose() * R1;
			const Vec3d theta = so3Log(C);
			const Vec3d lambdaTheta = state.lambda * theta;
			const Mat3d Arot = so3Exp(lambdaTheta);
			const Mat3d At = Arot.transpose();
			const Mat3d P = so3RightJacobianInv(theta);
			const Mat3d Jlam = so3RightJacobian(lambdaTheta);
			const SO3RightJacobianDerivativeCache dPCache = makeSO3RightJacobianDerivativeCache(theta);
			const SO3RightJacobianDerivativeCache dJlamCache = makeSO3RightJacobianDerivativeCache(lambdaTheta);
			const Mat3d Ct = C.transpose();
			const Vec3d relKappa = k1 - Ct * k0;
			const Vec3d relKappaTheta = P * relKappa;
			const Vec3d mvec = (1.0 - state.lambda) * G0 + state.lambda * (C * G1);
			const Vec3d nvec = R0.transpose() * (r1 - r0) / state.h;
			const Vec3d R0tDr = R0.transpose() * (r1 - r0);
			const Vec3d Ctk0 = Ct * k0;
			const Vec3d Atk0 = At * k0;
			const Vec3d Atmvec = At * mvec;
			const Vec3d Atnvec = At * nvec;
			const double invH = 1.0 / state.h;

			const auto fillColumn = [&](const Eigen::Index col,
										 const Vec3d &omega0, const Vec3d &rho0,
										 const Vec3d &omega1, const Vec3d &rho1) {
				const Vec3d c = omega1 - Ct * omega0;
				const Vec3d dtheta = P * c;
				const Vec3d lambdaDtheta = state.lambda * dtheta;
				Vec3d eta = Vec3d::Zero();
				if (!isExactlyZero(lambdaDtheta))
					eta.noalias() = Jlam * lambdaDtheta;
				const Mat3d dP = dRightJacobianInvSO3Cached(dPCache, dtheta);
				const Mat3d dJlam = dRightJacobianSO3Cached(dJlamCache, lambdaDtheta);
				const Vec3d dRelKappa = c.cross(Ctk0);
				const Vec3d deltaKappa1 = -eta.cross(Atk0)
						+ state.lambda * (dJlam * relKappaTheta
											+ Jlam * (dP * relKappa + P * dRelKappa));
				const Vec3d dm = state.lambda * (C * c.cross(G1));
				const Vec3d deltaGamma1 = -eta.cross(Atmvec) + At * dm;
				const Vec3d deltaKappa2 = invH * dtheta;
				const Vec3d dn = invH * (-omega0.cross(R0tDr) + C * rho1 - rho0);
				const Vec3d deltaGamma2 = -eta.cross(Atnvec) + At * dn;
				B.col(col) << deltaKappa1, deltaGamma1, deltaKappa2, deltaGamma2;
			};

			for (int component = 0; component < 6; ++component) {
				const Vec3d axis = Vec3d::Unit(component % 3);
				Vec3d omega0 = Vec3d::Zero();
				Vec3d rho0 = Vec3d::Zero();
				if (component < 3)
					rho0 = R0.transpose() * axis;
				else {
					omega0 = R0.transpose() * axis;
					rho0 = R0.transpose() * axis.cross(r0 - bases[state.leftRod].r);
				}
				fillColumn(component, omega0, rho0, Vec3d::Zero(), Vec3d::Zero());

				Vec3d omega1 = Vec3d::Zero();
				Vec3d rho1 = Vec3d::Zero();
				if (component < 3)
					rho1 = R1.transpose() * axis;
				else {
					omega1 = R1.transpose() * axis;
					rho1 = R1.transpose() * axis.cross(r1 - bases[state.rightRod].r);
				}
				fillColumn(6 + component, Vec3d::Zero(), Vec3d::Zero(), omega1, rho1);
			}
			return B;
		}

		void addLocalTangentToBlocks(TangentBlocks &blocks,
									 const StripAssemblyContext &context,
									 const MatXd &Klocal) const
	{
		if (Klocal.rows() != context.m || Klocal.cols() != context.m)
			return;
		const Eigen::Index p = context.m / 2;
		if (p <= 0 || 2 * p != context.m)
			return;
		blocks.self[context.leftRod].topLeftCorner(p, p).noalias() += Klocal.block(0, 0, p, p);
		blocks.self[context.rightRod].topLeftCorner(p, p).noalias() += Klocal.block(p, p, p, p);
		blocks.crossLR[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(0, p, p, p);
		blocks.crossRL[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(p, 0, p, p);
	}

	void addCompactForce(AssemblyResult &result,
						 const double weight,
						 const StripAssemblyContext &context,
						 const Cache &cache) const
	{
		const Eigen::Index p = cache.compactRows;
		const Eigen::Index r = rodDofCount();
		const Eigen::VectorXd fLocal = weight * cache.Bpcs.transpose() * cache.S;
		const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
		const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
		for (Eigen::Index i = 0; i < p; ++i) {
			result.force[leftBase + i] += fLocal[i];
			result.force[rightBase + i] += fLocal[p + i];
		}
	}

	void addCompactTangentToBlocks(TangentBlocks &blocks,
								   const StripAssemblyContext &context,
								   const MatXd &Klocal,
								   const Eigen::Index prefixRows) const
	{
		if (Klocal.rows() != 2 * prefixRows || Klocal.cols() != 2 * prefixRows)
			return;
		blocks.self[context.leftRod].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(0, 0, prefixRows, prefixRows);
		blocks.self[context.rightRod].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, prefixRows, prefixRows, prefixRows);
		blocks.crossLR[context.strip].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(0, prefixRows, prefixRows, prefixRows);
		blocks.crossRL[context.strip].topLeftCorner(prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, 0, prefixRows, prefixRows);
	}

	void addCompactTangentToDense(MatXd &K,
								  const StripAssemblyContext &context,
								  const MatXd &Klocal,
								  const Eigen::Index prefixRows) const
	{
		const Eigen::Index r = rodDofCount();
		const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
		const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
		K.block(leftBase, leftBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(0, 0, prefixRows, prefixRows);
		K.block(rightBase, rightBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, prefixRows, prefixRows, prefixRows);
		K.block(leftBase, rightBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(0, prefixRows, prefixRows, prefixRows);
		K.block(rightBase, leftBase, prefixRows, prefixRows).noalias() +=
				Klocal.block(prefixRows, 0, prefixRows, prefixRows);
	}

	void addCompactMaterialTangentToBlocks(TangentBlocks &blocks,
										   const StripAssemblyContext &context,
										   const Cache &cache,
										   const double weight) const
	{
		const Eigen::Index p = cache.compactRows;
		const MatXd Klocal = weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
		blocks.self[context.leftRod].topLeftCorner(p, p).noalias() += Klocal.block(0, 0, p, p);
		blocks.self[context.rightRod].topLeftCorner(p, p).noalias() += Klocal.block(p, p, p, p);
		blocks.crossLR[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(0, p, p, p);
		blocks.crossRL[context.strip].topLeftCorner(p, p).noalias() += Klocal.block(p, 0, p, p);
	}

	void addCompactForceAndTangentToBlocks(AssemblyResult &result,
										   const double weight,
										   const StripAssemblyContext &context,
										   const Cache &cache) const
	{
		addCompactForce(result, weight, context, cache);
		addCompactMaterialTangentToBlocks(*result.tangentBlocks, context, cache, weight);
	}

	MatXd compactMaterialTangentDense(const Cache &cache, const double weight) const
	{
		return weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
	}

	void addForceAndTangent(AssemblyResult &result,
							const double weight,
							const StripAssemblyContext &context,
							const Cache &cache) const
	{
		if (cache.compactRows > 0 && result.tangentBlocks) {
			addCompactForceAndTangentToBlocks(result, weight, context, cache);
			return;
		}
		if (cache.compactRows > 0) {
			addCompactForce(result, weight, context, cache);
			addCompactTangentToDense(result.tangent, context,
					compactMaterialTangentDense(cache, weight), cache.compactRows);
			return;
		}
		addForceOnly(result, weight, context.active, cache);
		const MatXd Klocal = weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
		if (result.tangentBlocks) {
			addLocalTangentToBlocks(*result.tangentBlocks, context, Klocal);
			return;
		}
		for (Eigen::Index i = 0; i < Klocal.rows(); ++i)
			for (Eigen::Index j = 0; j < Klocal.cols(); ++j)
				result.tangent(context.active[static_cast<std::size_t>(i)],
								 context.active[static_cast<std::size_t>(j)]) += Klocal(i, j);
	}
