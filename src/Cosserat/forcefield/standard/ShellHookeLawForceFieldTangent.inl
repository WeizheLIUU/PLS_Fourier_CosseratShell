	void addForceOnly(AssemblyResult &result, const double weight, const std::vector<int> &active, const Cache &cache) const
	{
		const Eigen::VectorXd fLocal = weight * cache.Bzeta.transpose() * cache.S;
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
						  const Vec12d &S,
						  const SectionStrains &q,
						  const GaussPoint &gp) const
	{
		SOFA_UNUSED(context);
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseFiniteDifference(q, bases, gp);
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
								const Mat12d &materialH,
								const SectionStrains &q,
								const GaussPoint &gp) const
	{
		if (!result.hasBaseTerms)
			return;
		const Mat12x Bbase = jacobianXiBaseFiniteDifference(q, bases, gp);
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

		Mat12x jacobianXiBaseFiniteDifference(const SectionStrains &q,
											  const std::vector<Transform> &bases,
											  const GaussPoint &gp) const
		{
			Mat12x B = Mat12x::Zero(12, 12);
			if (gp.strip >= stripTopologyCache.size())
				return B;
			const auto &topo = stripTopologyCache[gp.strip];
			if (topo.leftRod >= bases.size() || topo.rightRod >= bases.size())
				return B;

			const auto columnDof = [&](const Eigen::Index localCol) {
				if (localCol < 6)
					return static_cast<Eigen::Index>(topo.leftRod) * 6 + localCol;
				return static_cast<Eigen::Index>(topo.rightRod) * 6 + (localCol - 6);
			};

			for (Eigen::Index col = 0; col < 12; ++col) {
				const Eigen::Index dof = columnDof(col);
				const double eps = baseFiniteDifferenceStep(dof);
				std::vector<Transform> plusBases = bases;
				std::vector<Transform> minusBases = bases;
				perturbBase(plusBases, dof, eps);
				perturbBase(minusBases, dof, -eps);
				const StartPoses startsPlus = Cosserat::shell::rodStartPoses(q, plusBases, rodXNodes);
				const StartPoses startsMinus = Cosserat::shell::rodStartPoses(q, minusBases, rodXNodes);
				const ShellState plus = shellStrainAt(q, startsPlus, gp.strip, gp.x, gp.lambda);
				const ShellState minus = shellStrainAt(q, startsMinus, gp.strip, gp.x, gp.lambda);
				B.col(col).noalias() = (plus.Xi - minus.Xi) / (2.0 * eps);
			}
			return B;
		}

		double baseFiniteDifferenceStep(const Eigen::Index dof) const
		{
			const bool angular = (dof % 6) >= 3;
			return angular ? 1.0e-6 : 1.0e-6 * std::max(1.0, std::abs(length));
		}

		void perturbBase(std::vector<Transform> &dst,
						 const Eigen::Index dof,
						 const double delta) const
		{
			const std::size_t rod = static_cast<std::size_t>(dof / 6);
			const int component = static_cast<int>(dof % 6);
			if (rod >= dst.size())
				return;
			if (component < 3) {
				dst[rod].r[component] += delta;
				return;
			}
			Vec3d axis = Vec3d::Zero();
			axis[component - 3] = 1.0;
			dst[rod].R = so3Exp(delta * axis) * dst[rod].R;
		}

		Eigen::VectorXd finiteDifferenceBaseForce(const VecCoord &x,
												 const std::vector<Transform> &bases) const
		{
			const Eigen::Index bDofs = static_cast<Eigen::Index>(baseDofCount());
			Eigen::VectorXd force = Eigen::VectorXd::Zero(bDofs);
			for (Eigen::Index col = 0; col < bDofs; ++col) {
				const double eps = baseFiniteDifferenceStep(col);
				std::vector<Transform> plusBases = bases;
				std::vector<Transform> minusBases = bases;
				perturbBase(plusBases, col, eps);
				perturbBase(minusBases, col, -eps);
				const AssemblyResult plus = assemble(x, plusBases, false, false, false, false);
				const AssemblyResult minus = assemble(x, minusBases, false, false, false, false);
				force[col] = (plus.energy - minus.energy) / (2.0 * eps);
			}
			return force;
		}

		void fillFiniteDifferenceBaseForce(AssemblyResult &result,
										   const VecCoord &x,
										   const std::vector<Transform> &bases) const
		{
			if (!result.hasBaseTerms
				|| result.baseForce.size() != static_cast<Eigen::Index>(baseDofCount()))
				return;
			result.baseForce = finiteDifferenceBaseForce(x, bases);
		}

		void fillFiniteDifferenceBaseTangent(AssemblyResult &result,
											 const VecCoord &x,
											 const std::vector<Transform> &bases,
											 const bool needGeometric) const
		{
			if (!result.hasBaseTerms
				|| result.qBaseTangent.size() == 0
				|| result.baseQTangent.size() == 0
				|| result.baseTangent.size() == 0)
				return;

			const Eigen::Index qDofs = static_cast<Eigen::Index>(qSize());
			const Eigen::Index bDofs = static_cast<Eigen::Index>(baseDofCount());
			if (result.force.size() != qDofs || result.baseForce.size() != bDofs)
				return;

			result.qBaseTangent.setZero();
			result.baseQTangent.setZero();
			result.baseTangent.setZero();

			const auto qResidualAt = [&](const VecCoord &xEval,
										 const std::vector<Transform> &baseEval) {
				return assemble(xEval, baseEval, true, needGeometric, false, false);
			};

			for (Eigen::Index col = 0; col < bDofs; ++col) {
				const double eps = baseFiniteDifferenceStep(col);
				std::vector<Transform> plusBases = bases;
				std::vector<Transform> minusBases = bases;
				perturbBase(plusBases, col, eps);
				perturbBase(minusBases, col, -eps);
				const AssemblyResult plus = qResidualAt(x, plusBases);
				const AssemblyResult minus = qResidualAt(x, minusBases);
				if (plus.force.size() == qDofs && minus.force.size() == qDofs)
					result.qBaseTangent.col(col).noalias() = (plus.force - minus.force) / (2.0 * eps);

				const Eigen::VectorXd plusBaseForce = finiteDifferenceBaseForce(x, plusBases);
				const Eigen::VectorXd minusBaseForce = finiteDifferenceBaseForce(x, minusBases);
				if (plusBaseForce.size() == bDofs && minusBaseForce.size() == bDofs)
					result.baseTangent.col(col).noalias() = (plusBaseForce - minusBaseForce) / (2.0 * eps);
			}
			result.baseQTangent = result.qBaseTangent.transpose();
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
		if (useEnergyGradientResidual) {
			const Eigen::VectorXd fLocal = weight * cache.Bpcs.transpose() * cache.S;
			const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
			for (Eigen::Index i = 0; i < p; ++i) {
				result.force[leftBase + i] += fLocal[i];
				result.force[rightBase + i] += fLocal[p + i];
			}
			return;
		}
		const Vec6d S1 = cache.S.template segment<6>(0);
		const Vec6d S2 = cache.S.template segment<6>(6);
		Eigen::VectorXd fLeft(p);
		Eigen::VectorXd fRight(p);
		fLeft.noalias() = cache.compactBzeta1Left * S1;
		fLeft.noalias() += cache.compactBzeta2Left * S2;
		fRight.noalias() = cache.compactBzeta1Right * S1;
		fRight.noalias() += cache.compactBzeta2Right * S2;
		fLeft *= weight;
		fRight *= weight;
		const Eigen::Index leftBase = static_cast<Eigen::Index>(context.leftRod) * r;
		const Eigen::Index rightBase = static_cast<Eigen::Index>(context.rightRod) * r;
		for (Eigen::Index i = 0; i < p; ++i) {
			result.force[leftBase + i] += fLeft[i];
			result.force[rightBase + i] += fRight[i];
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
		if (useEnergyGradientResidual) {
			const MatXd Klocal = weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
			blocks.self[context.leftRod].topLeftCorner(p, p).noalias() +=
					Klocal.block(0, 0, p, p);
			blocks.self[context.rightRod].topLeftCorner(p, p).noalias() +=
					Klocal.block(p, p, p, p);
			blocks.crossLR[context.strip].topLeftCorner(p, p).noalias() +=
					Klocal.block(0, p, p, p);
			blocks.crossRL[context.strip].topLeftCorner(p, p).noalias() +=
					Klocal.block(p, 0, p, p);
			return;
		}
		const Mat12x HBpcs = cache.materialH * cache.Bpcs;
		auto H1L = HBpcs.topRows(6).leftCols(p);
		auto H2L = HBpcs.bottomRows(6).leftCols(p);
		auto H1R = HBpcs.topRows(6).rightCols(p);
		auto H2R = HBpcs.bottomRows(6).rightCols(p);
		auto LL = blocks.self[context.leftRod].topLeftCorner(p, p);
		auto RR = blocks.self[context.rightRod].topLeftCorner(p, p);
		auto LR = blocks.crossLR[context.strip].topLeftCorner(p, p);
		auto RL = blocks.crossRL[context.strip].topLeftCorner(p, p);

		LL.noalias() += weight * cache.compactBzeta1Left * H1L;
		LL.noalias() += weight * cache.compactBzeta2Left * H2L;
		LR.noalias() += weight * cache.compactBzeta1Left * H1R;
		LR.noalias() += weight * cache.compactBzeta2Left * H2R;
		RL.noalias() += weight * cache.compactBzeta1Right * H1L;
		RL.noalias() += weight * cache.compactBzeta2Right * H2L;
		RR.noalias() += weight * cache.compactBzeta1Right * H1R;
		RR.noalias() += weight * cache.compactBzeta2Right * H2R;
	}

	void addCompactGeometricTangentToBlocks(TangentBlocks &blocks,
											const StripAssemblyContext &context,
											const Cache &cache,
											const double weight) const
	{
		const Eigen::Index p = cache.compactRows;
		auto LL = blocks.self[context.leftRod].topLeftCorner(p, p);
		auto RR = blocks.self[context.rightRod].topLeftCorner(p, p);
		auto LR = blocks.crossLR[context.strip].topLeftCorner(p, p);
		auto RL = blocks.crossRL[context.strip].topLeftCorner(p, p);
		const Vec6d S1 = cache.S.template segment<6>(0);
		const Vec6d S2 = cache.S.template segment<6>(6);
		const Vec6d A1tS1 = cache.Axi1.transpose() * S1;
		const Vec6d A2tS2 = cache.Axi2.transpose() * S2;

		for (int a = 0; a < 6; ++a) {
			const double zScale = A1tS1[a] + A2tS2[a];
			const double leftDScale = cache.compactLeftScale * S1[a];
			const double leftZScale = cache.compactLeftScale * zScale - cache.compactInvH * S2[a];
			const double rightDScale = cache.compactRightScale * S1[a];
			const double rightZScale = cache.compactRightScale * zScale + cache.compactInvH * S2[a];
				LL.noalias() += (weight * leftDScale) * cache.compactDZdx1Left.a[a];
				LL.noalias() += (weight * leftZScale) * cache.compactZLeft.a[a];
				RR.noalias() += (weight * rightDScale) * cache.compactDZdx1Right.a[a];
				RR.noalias() += (weight * rightZScale) * cache.compactZRight.a[a];
			}

		const Vec3d S1a = S1.template segment<3>(0);
		const Vec3d S1b = S1.template segment<3>(3);
		const Vec3d S2a = S2.template segment<3>(0);
		const Vec3d S2b = S2.template segment<3>(3);
		MatX6d adjLeft(p, 6);
		MatX6d adjRight(p, 6);
		const auto fillAdj = [&](MatX6d &adj, const Eigen::Index colOffset) {
			for (Eigen::Index j = 0; j < p; ++j) {
				const Eigen::Index col = colOffset + j;
				const Vec3d w1 = cache.Bpcs.template block<3, 1>(0, col);
				const Vec3d v1 = cache.Bpcs.template block<3, 1>(3, col);
				const Vec3d w2 = cache.Bpcs.template block<3, 1>(6, col);
				const Vec3d v2 = cache.Bpcs.template block<3, 1>(9, col);
				adj.template block<1, 3>(j, 0) =
						(S1a.cross(w1) + S1b.cross(v1) + S2a.cross(w2) + S2b.cross(v2)).transpose();
				adj.template block<1, 3>(j, 3) =
						(S1b.cross(w1) + S2b.cross(w2)).transpose();
			}
		};
		fillAdj(adjLeft, 0);
		fillAdj(adjRight, p);
		LL.noalias() += weight * cache.compactZetaLeft * adjLeft.transpose();
		LR.noalias() += weight * cache.compactZetaLeft * adjRight.transpose();
		RL.noalias() += weight * cache.compactZetaRight * adjLeft.transpose();
		RR.noalias() += weight * cache.compactZetaRight * adjRight.transpose();
	}

	void addCompactForceAndTangentToBlocks(AssemblyResult &result,
										   const double weight,
										   const StripAssemblyContext &context,
										   const Cache &cache,
										   const bool needGeometric) const
	{
		addCompactForce(result, weight, context, cache);
		addCompactMaterialTangentToBlocks(*result.tangentBlocks, context, cache, weight);
		if (needGeometric && !useEnergyGradientResidual)
			addCompactGeometricTangentToBlocks(*result.tangentBlocks, context, cache, weight);
	}

	MatXd compactMaterialTangentDense(const Cache &cache, const double weight) const
	{
		const Eigen::Index p = cache.compactRows;
		if (useEnergyGradientResidual)
			return weight * cache.Bpcs.transpose() * cache.materialH * cache.Bpcs;
		const Mat12x HBpcs = cache.materialH * cache.Bpcs;
		MatXd out = MatXd::Zero(2 * p, 2 * p);
		auto H1L = HBpcs.topRows(6).leftCols(p);
		auto H2L = HBpcs.bottomRows(6).leftCols(p);
		auto H1R = HBpcs.topRows(6).rightCols(p);
		auto H2R = HBpcs.bottomRows(6).rightCols(p);
		auto LL = out.topLeftCorner(p, p);
		auto LR = out.topRightCorner(p, p);
		auto RL = out.bottomLeftCorner(p, p);
		auto RR = out.bottomRightCorner(p, p);
		LL.noalias() += weight * cache.compactBzeta1Left * H1L;
		LL.noalias() += weight * cache.compactBzeta2Left * H2L;
		LR.noalias() += weight * cache.compactBzeta1Left * H1R;
		LR.noalias() += weight * cache.compactBzeta2Left * H2R;
		RL.noalias() += weight * cache.compactBzeta1Right * H1L;
		RL.noalias() += weight * cache.compactBzeta2Right * H2L;
		RR.noalias() += weight * cache.compactBzeta1Right * H1R;
		RR.noalias() += weight * cache.compactBzeta2Right * H2R;
		return out;
	}

	void addForceAndTangent(AssemblyResult &result,
							const double weight,
							const StripAssemblyContext &context,
							const Cache &cache,
							const bool needGeometric) const
	{
		if (cache.compactRows > 0 && result.tangentBlocks) {
			addCompactForceAndTangentToBlocks(result, weight, context, cache, needGeometric);
			return;
		}
		if (cache.compactRows > 0)
			addCompactForce(result, weight, context, cache);
		else
			addForceOnly(result, weight, context.active, cache);
		if (cache.compactRows > 0) {
			MatXd Klocal = compactMaterialTangentDense(cache, weight);
			if (needGeometric && !useEnergyGradientResidual)
				Klocal += weight * kgeoFromCompactCache(cache);
			addCompactTangentToDense(result.tangent, context, Klocal, cache.compactRows);
			return;
		}
		const Mat12x HBpcs = cache.materialH * cache.Bpcs;
		MatXd Klocal(cache.Bzeta.cols(), cache.Bpcs.cols());
		Klocal.noalias() = cache.Bzeta.transpose() * HBpcs;
		Klocal *= weight;
		if (needGeometric)
			Klocal += weight * kgeoFromCache(cache);
		if (cache.compactRows > 0) {
			if (result.tangentBlocks)
				addCompactTangentToBlocks(*result.tangentBlocks, context, Klocal, cache.compactRows);
			else
				addCompactTangentToDense(result.tangent, context, Klocal, cache.compactRows);
			return;
		}
		if (result.tangentBlocks) {
			addLocalTangentToBlocks(*result.tangentBlocks, context, Klocal);
			return;
		}
		for (Eigen::Index i = 0; i < Klocal.rows(); ++i)
			for (Eigen::Index j = 0; j < Klocal.cols(); ++j)
				result.tangent(context.active[static_cast<std::size_t>(i)], context.active[static_cast<std::size_t>(j)]) += Klocal(i, j);
	}

	MatXd kgeoFromCompactCache(const Cache &cache) const
	{
		const Eigen::Index p = cache.compactRows;
		MatXd out = MatXd::Zero(2 * p, 2 * p);
		const Vec6d S1 = cache.S.template segment<6>(0);
		const Vec6d S2 = cache.S.template segment<6>(6);
		const Vec6d A1tS1 = cache.Axi1.transpose() * S1;
		const Vec6d A2tS2 = cache.Axi2.transpose() * S2;
		auto outLL = out.topLeftCorner(p, p);
		auto outRR = out.bottomRightCorner(p, p);

		for (int a = 0; a < 6; ++a) {
			const double zScale = A1tS1[a] + A2tS2[a];
			const double leftDScale = cache.compactLeftScale * S1[a];
			const double leftZScale = cache.compactLeftScale * zScale - cache.compactInvH * S2[a];
			const double rightDScale = cache.compactRightScale * S1[a];
			const double rightZScale = cache.compactRightScale * zScale + cache.compactInvH * S2[a];
			outLL.noalias() += leftDScale * cache.compactDZdx1Left.a[a]
							  + leftZScale * cache.compactZLeft.a[a];
			outRR.noalias() += rightDScale * cache.compactDZdx1Right.a[a]
							  + rightZScale * cache.compactZRight.a[a];
		}

		const Vec3d S1a = S1.template segment<3>(0);
		const Vec3d S1b = S1.template segment<3>(3);
		const Vec3d S2a = S2.template segment<3>(0);
		const Vec3d S2b = S2.template segment<3>(3);
		MatX6d adjLeft(p, 6);
		MatX6d adjRight(p, 6);
		const auto fillAdj = [&](MatX6d &adj, const Eigen::Index colOffset) {
			for (Eigen::Index j = 0; j < p; ++j) {
				const Eigen::Index col = colOffset + j;
				const Vec3d w1 = cache.Bpcs.template block<3, 1>(0, col);
				const Vec3d v1 = cache.Bpcs.template block<3, 1>(3, col);
				const Vec3d w2 = cache.Bpcs.template block<3, 1>(6, col);
				const Vec3d v2 = cache.Bpcs.template block<3, 1>(9, col);
				adj.template block<1, 3>(j, 0) =
						(S1a.cross(w1) + S1b.cross(v1) + S2a.cross(w2) + S2b.cross(v2)).transpose();
				adj.template block<1, 3>(j, 3) =
						(S1b.cross(w1) + S2b.cross(w2)).transpose();
			}
		};
		fillAdj(adjLeft, 0);
		fillAdj(adjRight, p);
		out.topLeftCorner(p, p).noalias() += cache.compactZetaLeft * adjLeft.transpose();
		out.topRightCorner(p, p).noalias() += cache.compactZetaLeft * adjRight.transpose();
		out.bottomLeftCorner(p, p).noalias() += cache.compactZetaRight * adjLeft.transpose();
		out.bottomRightCorner(p, p).noalias() += cache.compactZetaRight * adjRight.transpose();
		return out;
	}

	MatXd kgeoFromCache(const Cache &cache) const
	{
		if (cache.compactRows > 0)
			return kgeoFromCompactCache(cache);

		const Eigen::Index m = cache.zeta.rows();
		MatXd out = MatXd::Zero(m, m);
		const Vec6d S1 = cache.S.template segment<6>(0);
		const Vec6d S2 = cache.S.template segment<6>(6);
		const Vec6d A1tS1 = cache.Axi1.transpose() * S1;
		const Vec6d A2tS2 = cache.Axi2.transpose() * S2;

		for (int a = 0; a < 6; ++a) {
			out.noalias() += S1[a] * cache.dZdx1.a[a];
			out.noalias() += S2[a] * cache.dZdx2.a[a];
			out.noalias() += (A1tS1[a] + A2tS2[a]) * cache.Z.a[a];
		}

		MatX6d adjB(m, 6);
		for (Eigen::Index j = 0; j < m; ++j) {
			const Vec6d b1 = cache.Bpcs.template block<6, 1>(0, j);
			const Vec6d b2 = cache.Bpcs.template block<6, 1>(6, j);
			adjB.row(j) = (adTVector(b1, S1) + adTVector(b2, S2)).transpose();
		}
		out.noalias() += cache.zeta * adjB.transpose();
		return out;
	}
