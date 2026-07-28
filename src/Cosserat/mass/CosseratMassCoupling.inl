	CoupledMassBlocks makeEmptyCoupledMassBlocks() const
	{
		CoupledMassBlocks blocks;
		blocks.q = makeEmptyMassBlocks();
		blocks.qBase = MatXd::Zero(static_cast<Eigen::Index>(qSize()),
								   static_cast<Eigen::Index>(baseDofCount()));
		blocks.baseBase = MatXd::Zero(static_cast<Eigen::Index>(baseDofCount()),
									  static_cast<Eigen::Index>(baseDofCount()));
		return blocks;
	}

	void addBaseMassMatrixBlock(MatXd &target,
								const unsigned int rowRod,
								const unsigned int colRod,
								const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index row = static_cast<Eigen::Index>(6 * rowRod);
		const Eigen::Index col = static_cast<Eigen::Index>(6 * colRod);
		if (block.rows() != 6 || block.cols() != 6
			|| row + 6 > target.rows() || col + 6 > target.cols())
			return;
		target.block(row, col, 6, 6).noalias() += block;
	}

	void addQBaseMassMatrixBlock(MatXd &target,
								 const unsigned int qRod,
								 const unsigned int baseRod,
								 const Eigen::Ref<const MatXd> block) const
	{
		const Eigen::Index qBase = static_cast<Eigen::Index>(qRod) * rodDofCount();
		const Eigen::Index bBase = static_cast<Eigen::Index>(6 * baseRod);
		if (block.rows() != rodDofCount() || block.cols() != 6
			|| qBase + rodDofCount() > target.rows()
			|| bBase + 6 > target.cols())
			return;
		target.block(qBase, bBase, rodDofCount(), 6).noalias() += block;
	}

	CoupledMassBlocks assembleCoupledMassBlocks(const VecCoord &x,
												const std::vector<Transform> &bases)
	{
		CoupledMassBlocks blocks = makeEmptyCoupledMassBlocks();
		if (x.size() != stateEntryCount() || nRods < 2 || stripCount() == 0)
			return blocks;

		const Mat6d M6 = areaInertiaMatrix();
		const Vec6d massDiag = areaInertiaDiagonal();
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto starts = rodStartPoses(q, bases, rodXNodes);
		prepareTransverseCache(x, q, starts);
		const auto &stripContexts = stripContextsCached(x, q);
		const Eigen::Index r = rodDofCount();

		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (!context.firstCompactLeft || !context.firstCompactRight)
				continue;
			const MatX6d z0 = zetaRodAtGauss(q, left, gp, *context.firstCompactLeft);
			const MatX6d z1 = zetaRodAtGauss(q, right, gp, *context.firstCompactRight);
			const TransverseOperators ops = transverseOperatorsAt(q, starts, gp);
			const MatX6d zLeft = z0 * ops.left.transpose();
			const MatX6d zRight = z1 * ops.right.transpose();
			MatX6d wLeft = zLeft;
			MatX6d wRight = zRight;
			for (int c = 0; c < 6; ++c) {
				const double scale = gp.weight * massDiag[c];
				wLeft.col(c) *= scale;
				wRight.col(c) *= scale;
			}
			blocks.q.self[left].noalias() += zLeft * wLeft.transpose();
			blocks.q.self[right].noalias() += zRight * wRight.transpose();
			blocks.q.cross[gp.strip].noalias() += zLeft * wRight.transpose();

			const RodState stLeft = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
			const RodState stRight = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
			const Mat6d rawJLeft = baseVelocityJacobian(bases[left], stLeft.g);
			const Mat6d rawJRight = baseVelocityJacobian(bases[right], stRight.g);
			const Mat6d jLeft = ops.left * rawJLeft;
			const Mat6d jRight = ops.right * rawJRight;
			const Mat6d weightedJLeft = gp.weight * M6 * jLeft;
			const Mat6d weightedJRight = gp.weight * M6 * jRight;

			addQBaseMassMatrixBlock(blocks.qBase, left, left, zLeft * weightedJLeft);
			addQBaseMassMatrixBlock(blocks.qBase, left, right, zLeft * weightedJRight);
			addQBaseMassMatrixBlock(blocks.qBase, right, left, zRight * weightedJLeft);
			addQBaseMassMatrixBlock(blocks.qBase, right, right, zRight * weightedJRight);

			addBaseMassMatrixBlock(blocks.baseBase, left, left, jLeft.transpose() * weightedJLeft);
			addBaseMassMatrixBlock(blocks.baseBase, left, right, jLeft.transpose() * weightedJRight);
			addBaseMassMatrixBlock(blocks.baseBase, right, left, jRight.transpose() * weightedJLeft);
			addBaseMassMatrixBlock(blocks.baseBase, right, right, jRight.transpose() * weightedJRight);
		}
		symmetrizeMassBlocks(blocks.q);
		blocks.baseBase = (0.5 * (blocks.baseBase + blocks.baseBase.transpose())).eval();
		SOFA_UNUSED(r);
		return blocks;
	}

	const CoupledMassBlocks &assembleCoupledMassBlocksCached(const VecCoord &x,
															 const std::vector<Transform> &bases)
	{
		if (!coupledMassCacheValid
			|| !Cosserat::shell::sameVec6Coordinates(coupledMassCacheX, x)
			|| !Cosserat::shell::sameTransforms(coupledMassCacheBases, bases)) {
			coupledMassCache = assembleCoupledMassBlocks(x, bases);
			coupledMassCacheX = x;
			coupledMassCacheBases = bases;
			coupledMassCacheValid = true;
		}
		return coupledMassCache;
	}

	Eigen::VectorXd multiplyCoupledMass(const CoupledMassBlocks &blocks,
										const Eigen::VectorXd &qVelocity,
										const Eigen::VectorXd &baseVelocity,
										Eigen::VectorXd *baseOut = nullptr) const
	{
		Eigen::VectorXd qOut = multiplyMassBlocks(blocks.q, qVelocity);
		if (blocks.qBase.cols() == baseVelocity.size())
			qOut.noalias() += blocks.qBase * baseVelocity;
		if (baseOut) {
			*baseOut = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
			if (blocks.qBase.rows() == qVelocity.size())
				baseOut->noalias() += blocks.qBase.transpose() * qVelocity;
			if (blocks.baseBase.cols() == baseVelocity.size())
				baseOut->noalias() += blocks.baseBase * baseVelocity;
		}
		return qOut;
	}

	void addCoupledMassToMatrix(const CosseratMass<DataTypes> &owner,
								const sofa::core::behavior::MultiMatrixAccessor *matrix,
								const double mFact,
								const CoupledMassBlocks &blocks) const
	{
		if (!matrix || !owner.mstate)
			return;
		const auto *qState = owner.mstate.get();
		const auto qRef = matrix->getMatrix(qState);
		if (qRef)
			addMassBlocksToMatrix(qRef.matrix, qRef.offset, mFact, blocks.q);

		if (owner.l_baseFrameStates.size() == 1) {
			const auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return;
			const auto qb = matrix->getMatrix(qState, baseState);
			const auto bq = matrix->getMatrix(baseState, qState);
			const auto bb = matrix->getMatrix(baseState);
			if (qb)
				addDenseBlock(qb.matrix, qb.offRow, qb.offCol, mFact, blocks.qBase);
			if (bq)
				addDenseBlock(bq.matrix, bq.offRow, bq.offCol, mFact, blocks.qBase.transpose());
			if (bb)
				addDenseBlock(bb.matrix, bb.offset, bb.offset, mFact, blocks.baseBase);
			return;
		}
		for (unsigned int rod = 0; rod < nRods && rod < owner.l_baseFrameStates.size(); ++rod) {
			const auto *baseState = owner.l_baseFrameStates[rod];
			if (baseState == nullptr)
				continue;
			const Eigen::Index b = static_cast<Eigen::Index>(6 * rod);
			const auto qb = matrix->getMatrix(qState, baseState);
			const auto bq = matrix->getMatrix(baseState, qState);
			if (qb)
				addDenseBlock(qb.matrix, qb.offRow, qb.offCol,
									  mFact, blocks.qBase.middleCols(b, 6));
			if (bq)
				addDenseBlock(bq.matrix, bq.offRow, bq.offCol,
									  mFact, blocks.qBase.middleCols(b, 6).transpose());
		}
		for (unsigned int rowRod = 0; rowRod < nRods && rowRod < owner.l_baseFrameStates.size(); ++rowRod) {
			const auto *rowState = owner.l_baseFrameStates[rowRod];
			if (rowState == nullptr)
				continue;
			const Eigen::Index rowB = static_cast<Eigen::Index>(6 * rowRod);
			for (unsigned int colRod = 0; colRod < nRods && colRod < owner.l_baseFrameStates.size(); ++colRod) {
				const auto *colState = owner.l_baseFrameStates[colRod];
				if (colState == nullptr)
					continue;
				const Eigen::Index colB = static_cast<Eigen::Index>(6 * colRod);
				const auto bb = matrix->getMatrix(rowState, colState);
				if (bb)
					addDenseBlock(bb.matrix, bb.offRow, bb.offCol,
										  mFact, blocks.baseBase.block(rowB, colB, 6, 6));
			}
		}
	}

	void addCoupledConvectiveContribution(Eigen::VectorXd &qConvective,
										  Eigen::VectorXd &baseConvective,
										  const std::vector<std::vector<Vec6d>> &q,
										  const StartPoses &starts,
									  const std::vector<StripAssemblyContext> &stripContexts,
									  const std::vector<StripVelocityContext> &velocityContexts,
									  const std::vector<Transform> &bases,
									  const Eigen::VectorXd &baseVelocity) const
	{
		if (!includeZDot && !includeAd)
			return;
		const Mat6d M6 = areaInertiaMatrix();
		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const StripVelocityContext &velocityContext = velocityContexts[gp.strip];
			if (!context.firstCompactLeft || !context.firstCompactRight)
				continue;
			if (!velocityContext.rodVelocities)
				continue;
			const auto &qdotLeft = (*velocityContext.rodVelocities)[left];
			const auto &qdotRight = (*velocityContext.rodVelocities)[right];
			const bool hasZetaDot = velocityContext.zetaDotRodStarts
				&& (*velocityContext.zetaDotRodStarts)[left].size() == nSections
				&& (*velocityContext.zetaDotRodStarts)[right].size() == nSections;
			MatX6d z0;
			MatX6d z1;
			Vec6d aZ = Vec6d::Zero();
			MatX6d z0Dot;
			MatX6d z1Dot;
			TransverseOperators transverseOps;
			Vec6d transverseZeta = Vec6d::Zero();
			bool hasTransverseOps = false;
			if (includeZDot && hasZetaDot) {
				const auto &zetaDotLeft = (*velocityContext.zetaDotRodStarts)[left];
				const auto &zetaDotRight = (*velocityContext.zetaDotRodStarts)[right];
				auto leftData = zetaDirectionalRodAtGauss(
						q, qdotLeft, left, gp,
						*context.firstCompactLeft,
						zetaDotLeft);
				auto rightData = zetaDirectionalRodAtGauss(
						q, qdotRight, right, gp,
						*context.firstCompactRight,
						zetaDotRight);
				z0 = std::move(leftData.zeta);
				z1 = std::move(rightData.zeta);
				z0Dot = std::move(leftData.zetaDot);
				z1Dot = std::move(rightData.zetaDot);
			} else {
				z0 = zetaRodAtGauss(q, left, gp, *context.firstCompactLeft);
				z1 = zetaRodAtGauss(q, right, gp, *context.firstCompactRight);
			}

			const RodState stLeft = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
			const RodState stRight = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
			const Mat6d rawJLeft = baseVelocityJacobian(bases[left], stLeft.g);
			const Mat6d rawJRight = baseVelocityJacobian(bases[right], stRight.g);
			const Eigen::VectorXd baseVelLeft =
					baseVelocity.segment(static_cast<Eigen::Index>(6 * left), 6);
			const Eigen::VectorXd baseVelRight =
					baseVelocity.segment(static_cast<Eigen::Index>(6 * right), 6);

			const Vec6d etaLeftPoint = z0.transpose() * qdotLeft + rawJLeft * baseVelLeft;
			const Vec6d etaRightPoint = z1.transpose() * qdotRight + rawJRight * baseVelRight;
			MatX6d zLeft;
			MatX6d zRight;
			Mat6d jLeft;
			Mat6d jRight;
			{
				transverseZeta = transverseLogAtCached(q, starts, gp);
				const TransverseOperators baseOps = transverseOperatorsAt(q, starts, gp);
				const Mat6d &Aminus = baseOps.Aminus;
				Vec6d zetaDot = Vec6d::Zero();
				if (includeZDot && hasZetaDot)
					zetaDot = baseOps.Jinv
						* (etaRightPoint - Aminus * etaLeftPoint);
				transverseOps = includeZDot && hasZetaDot
					? transverseOperatorsDirectional(baseOps, transverseZeta, zetaDot)
					: baseOps;
				hasTransverseOps = true;
				zLeft = z0 * transverseOps.left.transpose();
				zRight = z1 * transverseOps.right.transpose();
				jLeft = transverseOps.left * rawJLeft;
				jRight = transverseOps.right * rawJRight;
				if (includeZDot && hasZetaDot) {
					const MatX6d zLeftDot = z0Dot * transverseOps.left.transpose() + z0 * transverseOps.leftDot.transpose();
					const MatX6d zRightDot = z1Dot * transverseOps.right.transpose() + z1 * transverseOps.rightDot.transpose();
					aZ.noalias() += zLeftDot.transpose() * qdotLeft + zRightDot.transpose() * qdotRight;
					aZ.noalias() += transverseOps.leftDot * (rawJLeft * baseVelLeft)
						+ transverseOps.rightDot * (rawJRight * baseVelRight);
				}
			}
			Vec6d eta = zLeft.transpose() * qdotLeft
					  + zRight.transpose() * qdotRight
					  + jLeft * baseVelLeft
					  + jRight * baseVelRight;
			if (includeZDot) {
				const Vec6d rawJDotLeft = baseVelocityJacobianDotTimesVelocity(
						bases[left], stLeft.g, etaLeftPoint, baseVelLeft);
				const Vec6d rawJDotRight = baseVelocityJacobianDotTimesVelocity(
						bases[right], stRight.g, etaRightPoint, baseVelRight);
				if (hasTransverseOps) {
					aZ.noalias() += transverseOps.left * rawJDotLeft + transverseOps.right * rawJDotRight;
				}
			}

			Vec6d generalized = Vec6d::Zero();
			if (includeZDot)
				generalized.noalias() += M6 * aZ;
			if (includeAd)
				generalized.noalias() -= adSE3(eta).transpose() * (M6 * eta);
			generalized *= gp.weight;

			const Eigen::Index leftQ = static_cast<Eigen::Index>(left) * rodDofCount();
			const Eigen::Index rightQ = static_cast<Eigen::Index>(right) * rodDofCount();
			qConvective.segment(leftQ, rodDofCount()).noalias() += zLeft * generalized;
			qConvective.segment(rightQ, rodDofCount()).noalias() += zRight * generalized;
			baseConvective.segment(static_cast<Eigen::Index>(6 * left), 6).noalias() += jLeft.transpose() * generalized;
			baseConvective.segment(static_cast<Eigen::Index>(6 * right), 6).noalias() += jRight.transpose() * generalized;
		}
	}

	void assembleCoupledForces(CosseratMass<DataTypes> &owner,
							   const VecCoord &x,
							   const VecDeriv &v,
							   const std::vector<Transform> &bases,
							   const Eigen::VectorXd &baseVelocity,
							   Eigen::VectorXd &qForce,
							   Eigen::VectorXd &baseForce)
	{
		qForce = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		baseForce = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		if (x.size() != stateEntryCount())
			return;
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto starts = rodStartPoses(q, bases, rodXNodes);
		prepareTransverseCache(x, q, starts);
		const auto &stripContexts = stripContextsCached(x, q);

		if (enableConvectiveInertia && (!velocityIsZero(v, x.size()) || baseVelocity.squaredNorm() != 0.0)) {
			const Eigen::VectorXd qdot = toVector(v, x.size());
			const auto velocityContexts = buildStripVelocityContexts(q, qdot, stripContexts);
			Eigen::VectorXd qConvective = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
			Eigen::VectorXd baseConvective = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
			addCoupledConvectiveContribution(qConvective, baseConvective, q, starts, stripContexts,
											 velocityContexts, bases, baseVelocity);
			qForce.noalias() -= qConvective;
			baseForce.noalias() -= baseConvective;
			if (owner.d_enableDiagnostics.getValue())
				writeVectorData(owner.d_lastConvectiveInertia, qConvective);
		} else if (owner.d_enableDiagnostics.getValue()) {
			writeVectorData(owner.d_lastConvectiveInertia,
							Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize())));
		}
		if (enableConsistentGravity) {
			const auto &g = owner.getContext()->getGravity();
			addCoupledGravityContribution(qForce, baseForce, q, starts, stripContexts,
									 bases, Vec3d(g[0], g[1], g[2]));
		}
	}

	template<typename SectionStrains>
	void addCoupledGravityContribution(Eigen::VectorXd &qForce,
									Eigen::VectorXd &baseForce,
									const SectionStrains &q,
									const StartPoses &starts,
									const std::vector<StripAssemblyContext> &stripContexts,
									const std::vector<Transform> &bases,
									const Vec3d &spatialGravity) const
	{
		if (spatialGravity.squaredNorm() == 0.0 || bases.size() < nRods)
			return;

		const Vec6d massDiag = areaInertiaDiagonal();
		const Eigen::Index r = rodDofCount();
		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (!context.firstCompactLeft || !context.firstCompactRight)
				continue;

			const MatX6d z0 = zetaRodAtGauss(q, left, gp, *context.firstCompactLeft);
			const MatX6d z1 = zetaRodAtGauss(q, right, gp, *context.firstCompactRight);
			const TransverseOperators ops = transverseOperatorsAt(q, starts, gp);
				const MatX6d zLeft = z0 * ops.left.transpose();
				const MatX6d zRight = z1 * ops.right.transpose();
			const Transform pose = shellPose(q, starts, gp);
			Vec6d bodyAcceleration = Vec6d::Zero();
			bodyAcceleration.template segment<3>(3) = pose.R.transpose() * spatialGravity;
			const Vec6d bodyWrench = massDiag.asDiagonal() * bodyAcceleration;

			const RodState stLeft = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
			const RodState stRight = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
			const Mat6d rawJLeft = baseVelocityJacobian(bases[left], stLeft.g);
			const Mat6d rawJRight = baseVelocityJacobian(bases[right], stRight.g);
			const Mat6d jLeft = ops.left * rawJLeft;
			const Mat6d jRight = ops.right * rawJRight;

			qForce.segment(static_cast<Eigen::Index>(left) * r, r).noalias() +=
					gp.weight * zLeft * bodyWrench;
			qForce.segment(static_cast<Eigen::Index>(right) * r, r).noalias() +=
					gp.weight * zRight * bodyWrench;
			baseForce.segment(static_cast<Eigen::Index>(6 * left), 6).noalias() +=
					gp.weight * jLeft.transpose() * bodyWrench;
			baseForce.segment(static_cast<Eigen::Index>(6 * right), 6).noalias() +=
					gp.weight * jRight.transpose() * bodyWrench;
		}
	}

	MatXd assembleMass(const VecCoord & /*x*/) const
	{
		return makeEmptyMassMatrix();
	}

	bool velocityIsZero(const VecDeriv &v, const std::size_t expectedSize) const
	{
		if (v.size() == 0)
			return true;
		for (std::size_t i = 0; i < v.size() && i < expectedSize; ++i)
			for (int c = 0; c < 6; ++c)
				if (v[i][c] != 0.0)
					return false;
		return true;
	}

	Eigen::VectorXd assembleConvectiveInertia(const VecCoord &x, const VecDeriv &v)
	{
		Eigen::VectorXd c = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		if (x.size() != stateEntryCount())
			return c;
		if (velocityIsZero(v, x.size()))
			return c;
		if (!includeZDot && !includeAd)
			return c;

		const Eigen::VectorXd qdot = toVector(v, x.size());
		const Mat6d M6 = areaInertiaMatrix();
		const auto q = toSectionStrains(x, nRods, nSections);
		const StartPoses starts = rodStartPoses(q, rodBases, rodXNodes);
		prepareTransverseCache(x, q, starts);
		const auto &stripContexts = stripContextsCached(x, q);
		const auto velocityContexts = buildStripVelocityContexts(q, qdot, stripContexts);
		if (shouldUseParallelAssembly())
			return assembleConvectiveParallel(q, starts, stripContexts, velocityContexts, M6);
		addConvectiveRange(c, q, starts, stripContexts, velocityContexts, M6, 0, gaussPoints.size());
		return c;
	}

private:
