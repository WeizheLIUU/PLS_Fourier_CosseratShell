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
		const auto &stripContexts = stripContextsCached(x, q, false);
		const Eigen::Index r = rodDofCount();

		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			if (!context.firstCompactLeft || !context.firstCompactRight)
				continue;
			const ZetaFirst z0 = zetaTaylor1RodAtGauss(q, left, gp, context.firstCompactLeft->starts);
			const ZetaFirst z1 = zetaTaylor1RodAtGauss(q, right, gp, context.firstCompactRight->starts);
			const MatX6d zLeft = (1.0 - gp.lambda) * z0.zeta;
			const MatX6d zRight = gp.lambda * z1.zeta;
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
			const Mat6d jLeft = (1.0 - gp.lambda) * baseVelocityJacobian(bases[left], stLeft.g);
			const Mat6d jRight = gp.lambda * baseVelocityJacobian(bases[right], stRight.g);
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
			|| !sameCoords(coupledMassCacheX, x)
			|| !sameBases(coupledMassCacheBases, bases)) {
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
										  const Eigen::VectorXd &qdot,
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
			const Eigen::VectorXd qdotLeft = velocityContext.qdotLeft.size() == rodDofCount()
												? velocityContext.qdotLeft
												: rodSegment(qdot, left);
			const Eigen::VectorXd qdotRight = velocityContext.qdotRight.size() == rodDofCount()
												 ? velocityContext.qdotRight
												 : rodSegment(qdot, right);
			const ZetaFirst z0 = zetaTaylor1RodAtGauss(q, left, gp, context.firstCompactLeft->starts);
			const ZetaFirst z1 = zetaTaylor1RodAtGauss(q, right, gp, context.firstCompactRight->starts);
			const MatX6d zLeft = (1.0 - gp.lambda) * z0.zeta;
			const MatX6d zRight = gp.lambda * z1.zeta;

			MatX6d zLeftDot = MatX6d::Zero(rodDofCount(), 6);
			MatX6d zRightDot = MatX6d::Zero(rodDofCount(), 6);
			if (includeZDot
				&& velocityContext.zetaDotLeftRodStarts.size() == nSections
				&& velocityContext.zetaDotRightRodStarts.size() == nSections) {
				zLeftDot = (1.0 - gp.lambda) * zetaTaylor1DirectionalRodAtGauss(
						q, qdotLeft, left, gp,
						context.firstCompactLeft->starts,
						velocityContext.zetaDotLeftRodStarts).zetaDot;
				zRightDot = gp.lambda * zetaTaylor1DirectionalRodAtGauss(
						q, qdotRight, right, gp,
						context.firstCompactRight->starts,
						velocityContext.zetaDotRightRodStarts).zetaDot;
			}

			const RodState stLeft = rodStateAtSectionS(q, starts, left, gp.section, localS(gp, left));
			const RodState stRight = rodStateAtSectionS(q, starts, right, gp.section, localS(gp, right));
			const Mat6d rawJLeft = baseVelocityJacobian(bases[left], stLeft.g);
			const Mat6d rawJRight = baseVelocityJacobian(bases[right], stRight.g);
			const Mat6d jLeft = (1.0 - gp.lambda) * rawJLeft;
			const Mat6d jRight = gp.lambda * rawJRight;
			const Eigen::VectorXd baseVelLeft =
					baseVelocity.segment(static_cast<Eigen::Index>(6 * left), 6);
			const Eigen::VectorXd baseVelRight =
					baseVelocity.segment(static_cast<Eigen::Index>(6 * right), 6);

			const Vec6d etaLeftPoint = z0.zeta.transpose() * qdotLeft + rawJLeft * baseVelLeft;
			const Vec6d etaRightPoint = z1.zeta.transpose() * qdotRight + rawJRight * baseVelRight;
			Vec6d eta = zLeft.transpose() * qdotLeft
					  + zRight.transpose() * qdotRight
					  + jLeft * baseVelLeft
					  + jRight * baseVelRight;
			Vec6d aZ = Vec6d::Zero();
			if (includeZDot) {
				aZ.noalias() += zLeftDot.transpose() * qdotLeft;
				aZ.noalias() += zRightDot.transpose() * qdotRight;
				aZ.noalias() += (1.0 - gp.lambda)
							  * baseVelocityJacobianDotTimesVelocity(
									  bases[left], stLeft.g, etaLeftPoint, baseVelLeft);
				aZ.noalias() += gp.lambda
							  * baseVelocityJacobianDotTimesVelocity(
									  bases[right], stRight.g, etaRightPoint, baseVelRight);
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
		const auto &stripContexts = stripContextsCached(x, q, false);

		if (enableConvectiveInertia && (!velocityIsZero(v, x.size()) || baseVelocity.squaredNorm() != 0.0)) {
			const Eigen::VectorXd qdot = toVector(v, x.size());
			const auto velocityContexts = buildStripVelocityContexts(q, qdot, stripContexts);
			Eigen::VectorXd qConvective = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
			Eigen::VectorXd baseConvective = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
			addCoupledConvectiveContribution(qConvective, baseConvective, q, starts, stripContexts,
											 velocityContexts, bases, qdot, baseVelocity);
			qForce.noalias() -= qConvective;
			baseForce.noalias() -= baseConvective;
			if (owner.d_enableDiagnostics.getValue())
				writeVectorData(owner.d_lastConvectiveInertia, qConvective);
		} else if (owner.d_enableDiagnostics.getValue()) {
			writeVectorData(owner.d_lastConvectiveInertia,
							Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize())));
		}
	}

	MatXd assembleProjectedMass(const VecCoord &x)
	{
		MatXd M = makeEmptyMassMatrix();
		if (x.size() != stateEntryCount())
			return M;

		const Vec6d massDiag = areaInertiaDiagonal();
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto &stripContexts = stripContextsCached(x, q, false);
		if (shouldUseParallelAssembly())
			M = assembleMassParallel(q, stripContexts, massDiag);
		else
			addMassRange(M, q, stripContexts, massDiag, 0, gaussPoints.size());
		M = 0.5 * (M + M.transpose());
		return M;
	}

	MatXd assembleMass(const VecCoord &x)
	{
		return assembleProjectedMass(x);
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
		const auto &stripContexts = stripContextsCached(x, q, false);
		const auto velocityContexts = buildStripVelocityContexts(q, qdot, stripContexts);
		if (shouldUseParallelAssembly())
			return assembleConvectiveParallel(q, stripContexts, velocityContexts, M6);

		for (const auto &gp : gaussPoints) {
			const auto [left, right] = stripPair(gp.strip);
			const StripAssemblyContext &context = stripContexts[gp.strip];
			const StripVelocityContext &velocityContext = velocityContexts[gp.strip];
			const Eigen::VectorXd &qdotActive = velocityContext.qdotActive;

			MatX6d zeta;
			MatX6d zetaDot;
			if (includeZDot) {
				const ZetaDirectional z0 = zetaTaylor1DirectionalLocalAtGauss(
						q, qdotActive, left, gp, context.activePos,
						context.firstLeft.first, velocityContext.zetaDotLeftStarts);
				const ZetaDirectional z1 = zetaTaylor1DirectionalLocalAtGauss(
						q, qdotActive, right, gp, context.activePos,
						context.firstRight.first, velocityContext.zetaDotRightStarts);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
				zetaDot = (1.0 - gp.lambda) * z0.zetaDot + gp.lambda * z1.zetaDot;
			} else {
				const ZetaFirst z0 = zetaTaylor1LocalAtX(q, left, gp.x, context.activePos, context.m, context.firstLeft.first);
				const ZetaFirst z1 = zetaTaylor1LocalAtX(q, right, gp.x, context.activePos, context.m, context.firstRight.first);
				zeta = (1.0 - gp.lambda) * z0.zeta + gp.lambda * z1.zeta;
			}

			const Vec6d eta = zeta.transpose() * qdotActive;
			Eigen::VectorXd local = Eigen::VectorXd::Zero(context.m);
			if (includeZDot) {
				const Vec6d aZ = zetaDot.transpose() * qdotActive;
				local.noalias() += zeta * (M6 * aZ);
			}
			if (includeAd)
				local.noalias() -= zeta * (adSE3(eta).transpose() * (M6 * eta));

			local *= gp.weight;
			for (Eigen::Index i = 0; i < local.size(); ++i)
				c[context.active[static_cast<std::size_t>(i)]] += local[i];
		}
		return c;
	}

private:
