	unsigned int nRods = 0;
	unsigned int nSections = 0;
	bool closed = true;
	double length = 1.0;
	double radius = 0.05;
	double width = 0.10;
	std::string geometryMode = "cylinder";
	std::vector<double> basePositions;
	std::vector<double> baseRotations;
	Mat12d H = Mat12d::Zero();
	std::vector<Mat12d> stripMaterialH;
	std::vector<double> rodLengths;
	std::vector<std::vector<double>> rodXNodes;
	std::vector<Transform> rodBases;
	std::vector<GaussPoint> gaussPoints;
	std::vector<Vec12d> referenceXi;
	VecCoord referenceRest;
	std::vector<StripTopologyContext> stripTopologyCache;
	bool drawStrainEnergy = true;
	std::string drawColorQuantity = "energyDensity";
	bool drawAutoRange = false;
	double drawEnergyMin = 0.0;
	double drawEnergyMax = 1.0;
	double drawOverlayAlpha = 0.65;
	unsigned int drawSamplesPerSection = 6;
	unsigned int drawSamplesPerStrip = 4;
	bool parallelAssembly = true;
	unsigned int parallelAssemblyThreads = 8;
	unsigned int parallelAssemblyMinGaussPoints = 64;
	bool assemblyCacheValid = false;
	bool assemblyCacheHasTangent = false;
	bool assemblyCacheBaseTerms = false;
	bool assemblyCacheBaseTangent = false;
	VecCoord assemblyCacheX;
	std::vector<Transform> assemblyCacheBases;
	AssemblyResult assemblyCache;

	std::size_t stateEntryCount() const { return static_cast<std::size_t>(nRods) * nSections; }
	std::size_t qSize() const { return stateEntryCount() * 6; }
	std::size_t baseDofCount() const { return static_cast<std::size_t>(nRods) * 6; }
	Eigen::Index rodDofCount() const { return static_cast<Eigen::Index>(nSections * 6); }
	unsigned int stripCount() const { return closed ? nRods : (nRods > 0 ? nRods - 1 : 0); }

	TangentBlocks makeEmptyTangentBlocks(const bool lazy = false) const
	{
		const Eigen::Index r = rodDofCount();
		TangentBlocks blocks;
		blocks.self.resize(nRods);
		blocks.crossLR.resize(stripCount());
		if (lazy)
			return blocks;
		for (auto &block : blocks.self)
			block = MatXd::Zero(r, r);
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			blocks.crossLR[strip] = MatXd::Zero(r, r);
		}
		return blocks;
	}

	void ensureTangentBlock(MatXd &block) const
	{
		const Eigen::Index r = rodDofCount();
		if (block.rows() != r || block.cols() != r)
			block = MatXd::Zero(r, r);
	}

	void mergeTangentBlocks(TangentBlocks &dst, const TangentBlocks &src) const
	{
		for (unsigned int rod = 0; rod < nRods && rod < dst.self.size() && rod < src.self.size(); ++rod) {
			if (src.self[rod].size() == 0)
				continue;
			ensureTangentBlock(dst.self[rod]);
			dst.self[rod].noalias() += src.self[rod];
		}
		for (unsigned int strip = 0; strip < stripCount()
			 && strip < dst.crossLR.size() && strip < src.crossLR.size(); ++strip) {
			if (src.crossLR[strip].size() != 0) {
				ensureTangentBlock(dst.crossLR[strip]);
				dst.crossLR[strip].noalias() += src.crossLR[strip];
			}
		}
	}

	MatXd denseTangentFromBlocks(const TangentBlocks &blocks) const
	{
		const Eigen::Index r = rodDofCount();
		MatXd K = MatXd::Zero(static_cast<Eigen::Index>(qSize()), static_cast<Eigen::Index>(qSize()));
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			K.block(base, base, r, r).noalias() += blocks.self[rod];
		}
		for (unsigned int strip = 0; strip < stripCount()
			 && strip < blocks.crossLR.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			if (left == right) {
				K.block(leftBase, leftBase, r, r).noalias() += blocks.crossLR[strip];
				K.block(leftBase, leftBase, r, r).noalias() += blocks.crossLR[strip].transpose();
			} else {
				K.block(leftBase, rightBase, r, r).noalias() += blocks.crossLR[strip];
				K.block(rightBase, leftBase, r, r).noalias() += blocks.crossLR[strip].transpose();
			}
		}
		return K;
	}

	MatXd denseTangentOf(const AssemblyResult &result) const
	{
		return result.tangentBlocks
			? denseTangentFromBlocks(*result.tangentBlocks)
			: MatXd::Zero(static_cast<Eigen::Index>(qSize()), static_cast<Eigen::Index>(qSize()));
	}

	Eigen::VectorXd multiplyTangentBlocks(const TangentBlocks &blocks, const Eigen::VectorXd &dx) const
	{
		const Eigen::Index r = rodDofCount();
		Eigen::VectorXd out = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const Eigen::Index base = static_cast<Eigen::Index>(rod) * r;
			out.segment(base, r).noalias() += blocks.self[rod] * dx.segment(base, r);
		}
		for (unsigned int strip = 0; strip < stripCount()
			 && strip < blocks.crossLR.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const Eigen::Index leftBase = static_cast<Eigen::Index>(left) * r;
			const Eigen::Index rightBase = static_cast<Eigen::Index>(right) * r;
			if (left == right) {
				out.segment(leftBase, r).noalias() += blocks.crossLR[strip] * dx.segment(leftBase, r);
				out.segment(leftBase, r).noalias() += blocks.crossLR[strip].transpose() * dx.segment(leftBase, r);
			} else {
				out.segment(leftBase, r).noalias() += blocks.crossLR[strip] * dx.segment(rightBase, r);
				out.segment(rightBase, r).noalias() += blocks.crossLR[strip].transpose() * dx.segment(leftBase, r);
			}
		}
		return out;
	}

	Eigen::VectorXd multiplyTangent(const AssemblyResult &result, const Eigen::VectorXd &dx) const
	{
		return result.tangentBlocks
			? multiplyTangentBlocks(*result.tangentBlocks, dx)
			: Eigen::VectorXd::Zero(static_cast<Eigen::Index>(qSize()));
	}

	void addTangentBlocksToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
								  const unsigned int offset,
								  const double factor,
								  const TangentBlocks &blocks) const
	{
		const Eigen::Index r = rodDofCount();
		const unsigned int ur = static_cast<unsigned int>(r);
		for (unsigned int rod = 0; rod < nRods && rod < blocks.self.size(); ++rod) {
			const unsigned int base = offset + rod * ur;
			addDenseBlock(matrix, base, base, factor, blocks.self[rod]);
		}
		for (unsigned int strip = 0; strip < stripCount()
			 && strip < blocks.crossLR.size(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const unsigned int leftBase = offset + left * ur;
			const unsigned int rightBase = offset + right * ur;
			if (left == right) {
				addDenseBlock(matrix, leftBase, leftBase, factor, blocks.crossLR[strip]);
				addDenseBlock(matrix, leftBase, leftBase, factor, blocks.crossLR[strip].transpose());
			} else {
				addDenseBlock(matrix, leftBase, rightBase, factor, blocks.crossLR[strip]);
				addDenseBlock(matrix, rightBase, leftBase, factor, blocks.crossLR[strip].transpose());
			}
		}
	}

	void addTangentToMatrix(sofa::linearalgebra::BaseMatrix *matrix,
							const unsigned int offset,
							const double factor,
							const AssemblyResult &result) const
	{
		if (result.tangentBlocks)
			addTangentBlocksToMatrix(matrix, offset, factor, *result.tangentBlocks);
	}

	void addBaseForceToMultiVec(const ShellHookeLawForceField<DataTypes> &owner,
								sofa::core::MultiVecDerivId fId,
								const AssemblyResult &result,
								const double factor) const
	{
		if (!result.hasBaseTerms || result.baseForce.size() != static_cast<Eigen::Index>(baseDofCount()))
			return;
		Cosserat::shell::addLinkedBaseValues(owner.l_baseFrameStates, nRods, fId, result.baseForce, factor);
	}

	Eigen::VectorXd readBaseDx(const ShellHookeLawForceField<DataTypes> &owner,
								   const sofa::core::MechanicalParams *mparams) const
	{
		if (!mparams)
			return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(baseDofCount()));
		return Cosserat::shell::readLinkedBaseValues(
				owner.l_baseFrameStates, nRods,
				[mparams](const auto *state) { return mparams->readDx(state); });
	}

	void addBaseDerivativeToMultiVec(const ShellHookeLawForceField<DataTypes> &owner,
									 sofa::core::MultiVecDerivId dfId,
									 const Eigen::VectorXd &dfBase,
									 const double factor) const
	{
		Cosserat::shell::addLinkedBaseValues(owner.l_baseFrameStates, nRods, dfId, dfBase, factor);
	}

	void addBaseTermsToMatrix(const ShellHookeLawForceField<DataTypes> &owner,
							  const sofa::core::behavior::MultiMatrixAccessor *matrix,
							  const double factor,
							  const AssemblyResult &result) const
	{
		if (!matrix || !result.hasBaseTerms
			|| result.qBaseTangent.size() == 0
			|| result.baseQTangent.size() == 0
			|| result.baseTangent.size() == 0)
			return;
		const auto *qState = owner.mstate.get();
		if (!qState)
			return;
		if (owner.l_baseFrameStates.size() == 1) {
			const auto *baseState = owner.l_baseFrameStates[0];
			if (baseState == nullptr)
				return;
			const auto qb = matrix->getMatrix(qState, baseState);
			const auto bq = matrix->getMatrix(baseState, qState);
			const auto bb = matrix->getMatrix(baseState);
			if (qb)
				addDenseBlock(qb.matrix, qb.offRow, qb.offCol, factor, result.qBaseTangent);
			if (bq)
				addDenseBlock(bq.matrix, bq.offRow, bq.offCol, factor, result.baseQTangent);
			if (bb)
				addDenseBlock(bb.matrix, bb.offset, bb.offset, factor, result.baseTangent);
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
									  factor, result.qBaseTangent.middleCols(b, 6));
			if (bq)
				addDenseBlock(bq.matrix, bq.offRow, bq.offCol,
									  factor, result.baseQTangent.middleRows(b, 6));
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
										  factor, result.baseTangent.block(rowB, colB, 6, 6));
			}
		}
	}
