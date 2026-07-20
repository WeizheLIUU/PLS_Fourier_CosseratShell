	void configure(const ShellHookeLawForceField<DataTypes> &owner)
		{
			nRods = owner.d_nRods.getValue();
			nSections = owner.d_nSections.getValue();
			length = owner.d_length.getValue();
		radius = owner.d_radius.getValue();
		width = owner.d_width.getValue();
		geometryMode = owner.d_geometryMode.getValue();
		closed = owner.d_closed.getValue() && !Cosserat::shell::isPlateGeometry(geometryMode);
		const auto &basePosData = owner.d_basePositions.getValue();
		basePositions.assign(basePosData.begin(), basePosData.end());
		parallelAssembly = owner.d_parallelAssembly.getValue();
		parallelAssemblyThreads = owner.d_parallelAssemblyThreads.getValue();
		parallelAssemblyMinGaussPoints = owner.d_parallelAssemblyMinGaussPoints.getValue();
		tipClampStiffness = std::max(0.0, static_cast<double>(owner.d_tipClampStiffness.getValue()));
		tipClampAngularStiffness = std::max(0.0, static_cast<double>(owner.d_tipClampAngularStiffness.getValue()));
		if (tipClampAngularStiffness == 0.0)
			tipClampAngularStiffness = tipClampStiffness;
		drawStrainEnergy = owner.d_drawStrainEnergy.getValue();
		drawColorQuantity = owner.d_drawColorQuantity.getValue();
		drawAutoRange = owner.d_drawAutoRange.getValue();
		drawEnergyMin = owner.d_drawEnergyMin.getValue();
		drawEnergyMax = owner.d_drawEnergyMax.getValue();
		drawOverlayAlpha = owner.d_drawOverlayAlpha.getValue();
		drawSamplesPerSection = std::max(1u, owner.d_drawSamplesPerSection.getValue());
		drawSamplesPerStrip = std::max(1u, owner.d_drawSamplesPerStrip.getValue());
		H = makeShellMaterialMatrix(owner.d_youngModulus.getValue(),
									owner.d_poissonRatio.getValue(),
									owner.d_shellThickness.getValue(),
									owner.d_shearCorrection.getValue(),
									owner.d_drillingCorrection.getValue(),
									owner.d_constitutiveModel.getValue());
		const double axialScale = std::max(1.0e-8, static_cast<double>(owner.d_axialKinematicScale.getValue()));
		const double transverseScale = std::max(1.0e-8, static_cast<double>(owner.d_transverseKinematicScale.getValue()));
		if (axialScale != 1.0 || transverseScale != 1.0) {
			Mat12d D = Mat12d::Identity();
			D.block<6, 6>(0, 0) *= axialScale;
			D.block<6, 6>(6, 6) *= transverseScale;
			H = D.transpose() * H * D;
		}
		const auto axial = Cosserat::shell::makeRodAxialDiscretization(
			nRods, nSections, length, owner.d_rodLengths.getValue());
		rodLengths = axial.lengths;
		rodXNodes = axial.nodes;
		rodBases = Cosserat::shell::makeRodReferenceBases(
			nRods, radius, width, basePositions, geometryMode, closed);

		buildStripMaterialMatrices();
		buildStripTopologyCache();
		buildGaussPoints();
		invalidateCache();
	}

	double sectionLength(const unsigned int rod, const unsigned int sec) const
	{
		const auto &nodes = rodXNodes[std::min<unsigned int>(rod, nRods - 1)];
		return nodes[sec + 1] - nodes[sec];
	}

	double localS(const GaussPoint &gp, const unsigned int rod) const
	{
		return gp.alpha * sectionLength(rod, gp.section);
	}

	RodState rodStateAtGauss(const SectionStrains &q,
							 const StartPoses &starts,
							 const unsigned int rod,
							 const GaussPoint &gp) const
	{
		return rodStateAtSectionS(q, starts, rod, gp.section, localS(gp, rod));
	}

	void buildStripMaterialMatrices()
	{
		stripMaterialH.clear();
		stripMaterialH.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip)
			stripMaterialH.push_back(H);
	}

	void buildStripTopologyCache()
	{
		stripTopologyCache.clear();
		stripTopologyCache.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			StripTopologyContext topo;
			topo.leftRod = left;
			topo.rightRod = right;
			topo.active = activeDofs(nSections, left, right);
			topo.m = static_cast<Eigen::Index>(topo.active.size());
			stripTopologyCache.push_back(std::move(topo));
		}
	}

	const Mat12d &materialMatrixForStrip(const unsigned int strip) const
	{
		if (strip < stripMaterialH.size())
			return stripMaterialH[strip];
		return H;
	}

		void buildReference(const VecCoord &rest, const std::vector<Transform> &referenceBases)
		{
			referenceXi.clear();
			referenceRest = rest;
			invalidateCache();
			if (rest.size() != stateEntryCount() || referenceBases.size() != nRods)
				return;
			referenceXi.reserve(gaussPoints.size());
			const auto q = toSectionStrains(rest, nRods, nSections);
			const auto starts = Cosserat::shell::rodStartPoses(q, referenceBases, rodXNodes);
			const auto exactPointSteps = buildExactPointStepCache(q, starts);
			for (const auto &gp : gaussPoints)
				referenceXi.push_back(shellStrain(exactPointSteps, gp).Xi);
	}

		void invalidateCache()
		{
			assemblyCacheValid = false;
			assemblyCacheHasTangent = false;
			assemblyCacheBaseTerms = false;
			assemblyCacheBaseTangent = false;
			assemblyCacheX.clear();
			assemblyCache = AssemblyResult();
		}

		std::vector<Transform> currentRodBases(const ShellHookeLawForceField<DataTypes> &owner,
											   const bool useLinkedBaseStates) const
		{
			return Cosserat::shell::readLinkedRodBases(owner.l_baseFrameStates, rodBases, nRods, useLinkedBaseStates);
		}

	bool hasPerRodBaseForceState(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return Cosserat::shell::hasIndependentRodBaseStates(owner.l_baseFrameStates, nRods);
	}

	bool shouldAssembleBaseTerms(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return owner.d_assembleBaseFrameForces.getValue()
			&& owner.d_useBaseFrameStatesInAssembly.getValue()
			&& owner.d_baseFrameStatesAreIndependent.getValue()
			&& hasPerRodBaseForceState(owner);
	}

	bool shouldAssembleBaseTangent(const ShellHookeLawForceField<DataTypes> &owner) const
	{
		return shouldAssembleBaseTerms(owner)
			&& owner.d_assembleBaseFrameTangent.getValue();
	}

		const AssemblyResult &assembleCached(const VecCoord &x,
											 const bool needTangent,
											 const ShellHookeLawForceField<DataTypes> &owner)
			{
				const std::vector<Transform> bases = currentRodBases(
						owner, owner.d_useBaseFrameStatesInAssembly.getValue());
				const bool needBaseTerms = shouldAssembleBaseTerms(owner);
				const bool needBaseTangent = needTangent && shouldAssembleBaseTangent(owner);
				const bool cacheUsable = assemblyCacheValid
							  && Cosserat::shell::sameVec6Coordinates(assemblyCacheX, x)
							  && Cosserat::shell::sameTransforms(assemblyCacheBases, bases)
								  && assemblyCacheBaseTerms == needBaseTerms
								  && assemblyCacheBaseTangent == needBaseTangent
								  && (!needTangent || assemblyCacheHasTangent);
				if (!cacheUsable) {
					assemblyCache = assemble(x, bases, needTangent, needBaseTerms, needBaseTangent);
					assemblyCacheX = x;
					assemblyCacheBases = bases;
					assemblyCacheValid = true;
					assemblyCacheHasTangent = needTangent;
					assemblyCacheBaseTerms = needBaseTerms;
					assemblyCacheBaseTangent = needBaseTangent;
			}
			return assemblyCache;
		}

	struct ExactSectionStep {
		Mat6d P = Mat6d::Identity();
		Mat6d Jloc = Mat6d::Identity();
	};

	using ExactStepCache = std::vector<std::vector<ExactSectionStep>>;

	struct ExactPointStep {
		Mat6d P = Mat6d::Identity();
		Mat6d Jloc = Mat6d::Identity();
		RodState state;
	};

	using ExactPointCache = std::vector<std::vector<ExactPointStep>>;

	struct RodCompactTrace {
		std::vector<MatX6d> exactStarts;
	};

	using RodCompactTraceCache = std::vector<RodCompactTrace>;

	struct StripAssemblyContext {
		unsigned int strip = 0;
		unsigned int leftRod = 0;
		unsigned int rightRod = 0;
	std::vector<int> active;
	Eigen::Index m = 0;
		const RodCompactTrace *leftCompact = nullptr;
		const RodCompactTrace *rightCompact = nullptr;
	};

		AssemblyResult assemble(const VecCoord &x,
								const std::vector<Transform> &bases,
								const bool needTangent,
								const bool needBaseTerms,
								const bool needBaseTangent) const
		{
		const bool useTangentBlocks = needTangent;
		AssemblyResult result = makeEmptyAssembly(needTangent, useTangentBlocks, needBaseTerms, needBaseTangent);

			const auto q = toSectionStrains(x, nRods, nSections);
			const auto starts = Cosserat::shell::rodStartPoses(q, bases, rodXNodes);
		const ExactStepCache exactSteps = buildExactStepCache(q);
		const ExactPointCache exactPointSteps = buildExactPointStepCache(q, starts);
		const RodCompactTraceCache compactTraceCache = buildRodCompactTraceCache(q, exactSteps);
		std::vector<StripAssemblyContext> stripContexts;
		stripContexts.reserve(stripCount());
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			stripContexts.push_back(buildStripContext(strip, compactTraceCache));
		}

			if (shouldUseParallelAssembly(needTangent)) {
				result = assembleParallel(q, starts, exactPointSteps, stripContexts,
										  needTangent, useTangentBlocks, needBaseTerms, needBaseTangent, bases);
			} else {
				addGaussRange(result, q, starts, exactPointSteps, stripContexts,
							  needTangent, needBaseTerms, needBaseTangent, bases, 0, gaussPoints.size());
			}
			addTipRestShapeContribution(result, x, bases, needTangent, needBaseTangent);
			return result;
			}

private:
	using SectionStrains = std::vector<std::vector<Vec6d>>;
	using StartPoses = std::vector<std::vector<Transform>>;

	struct Cache {
		Vec12d S = Vec12d::Zero();
		Mat12d materialH = Mat12d::Zero();
		Mat12x Bpcs;
		Eigen::Index compactRows = 0;
	};

	Vec6d tipCoordinates(const VecCoord &x, const std::vector<Transform> &bases,
						 const unsigned int rod) const
	{
		Vec6d value = Vec6d::Zero();
		if (rod >= nRods || x.size() != stateEntryCount() || rod >= bases.size())
			return value;
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto starts = Cosserat::shell::rodStartPoses(q, bases, rodXNodes);
		const RodState tip = rodStateAtSectionS(q, starts, rod, nSections - 1,
				sectionLength(rod, nSections - 1));
		value.head<3>() = tip.g.r;
		value.tail<3>() = so3Log(tip.g.R);
		return value;
	}

	Vec6d tipError(const VecCoord &x, const std::vector<Transform> &bases,
					 const unsigned int rod) const
	{
		Vec6d error = Vec6d::Zero();
		if (referenceRest.size() != stateEntryCount() || rod >= nRods || rod >= bases.size())
			return error;
		const auto q = toSectionStrains(x, nRods, nSections);
		const auto starts = Cosserat::shell::rodStartPoses(q, bases, rodXNodes);
		const RodState tip = rodStateAtSectionS(q, starts, rod, nSections - 1,
				sectionLength(rod, nSections - 1));
		const auto qRef = toSectionStrains(referenceRest, nRods, nSections);
		const auto refStarts = Cosserat::shell::rodStartPoses(qRef, rodBases, rodXNodes);
		const RodState referenceTip = rodStateAtSectionS(qRef, refStarts, rod, nSections - 1,
				sectionLength(rod, nSections - 1));
		error.head<3>() = tip.g.r - referenceTip.g.r;
		error.tail<3>() = so3Log(tip.g.R * referenceTip.g.R.transpose());
		return error;
	}

	Vec6d tipCoordinateDerivative(const VecCoord &x, const std::vector<Transform> &bases,
								 const unsigned int rod, const int qDof, const int baseDof) const
	{
		constexpr double eps = 1.0e-7;
		VecCoord plusX = x;
		VecCoord minusX = x;
		std::vector<Transform> plusBases = bases;
		std::vector<Transform> minusBases = bases;
		if (qDof >= 0) {
			const std::size_t entry = static_cast<std::size_t>(qDof / 6);
			const int component = qDof % 6;
			if (entry >= plusX.size())
				return Vec6d::Zero();
			plusX[entry][component] += eps;
			minusX[entry][component] -= eps;
		} else if (baseDof >= 0) {
			const unsigned int baseRod = static_cast<unsigned int>(baseDof / 6);
			const int component = baseDof % 6;
			if (baseRod >= plusBases.size())
				return Vec6d::Zero();
			if (component < 3) {
				plusBases[baseRod].r[component] += eps;
				minusBases[baseRod].r[component] -= eps;
			} else {
				Vec3d axis = Vec3d::Zero();
				axis[component - 3] = 1.0;
				plusBases[baseRod].R = so3Exp(eps * axis) * plusBases[baseRod].R;
				minusBases[baseRod].R = so3Exp(-eps * axis) * minusBases[baseRod].R;
			}
		} else {
			return Vec6d::Zero();
		}
		const Vec6d plus = tipCoordinates(plusX, plusBases, rod);
		const Vec6d minus = tipCoordinates(minusX, minusBases, rod);
		Vec6d derivative = (plus - minus) / (2.0 * eps);
		// The rotation coordinates above are logarithms.  Around pi their direct
		// subtraction is discontinuous; use the relative rotation derivative.
		if (qDof >= 0 || baseDof >= 0) {
			const auto qPlus = toSectionStrains(plusX, nRods, nSections);
			const auto qMinus = toSectionStrains(minusX, nRods, nSections);
			const auto startsPlus = Cosserat::shell::rodStartPoses(qPlus, plusBases, rodXNodes);
			const auto startsMinus = Cosserat::shell::rodStartPoses(qMinus, minusBases, rodXNodes);
			const RodState tipPlus = rodStateAtSectionS(qPlus, startsPlus, rod, nSections - 1,
					sectionLength(rod, nSections - 1));
			const RodState tipMinus = rodStateAtSectionS(qMinus, startsMinus, rod, nSections - 1,
					sectionLength(rod, nSections - 1));
			derivative.tail<3>() = so3Log(tipPlus.g.R * tipMinus.g.R.transpose()) / (2.0 * eps);
		}
		return derivative;
	}

	void addTipRestShapeContribution(AssemblyResult &result, const VecCoord &x,
								 const std::vector<Transform> &bases,
								 const bool needTangent, const bool needBaseTangent) const
	{
		if (tipClampStiffness <= 0.0 || x.size() != stateEntryCount())
			return;
		const Eigen::Index r = rodDofCount();
		Mat6d stiffness = Mat6d::Zero();
		stiffness.diagonal().head<3>().setConstant(tipClampStiffness);
		stiffness.diagonal().tail<3>().setConstant(tipClampAngularStiffness);
		for (unsigned int rod = 0; rod < nRods; ++rod) {
			const Vec6d error = tipError(x, bases, rod);
			result.energy += 0.5 * error.dot(stiffness * error);
			MatXd jq = MatXd::Zero(6, r);
			for (Eigen::Index local = 0; local < r; ++local)
				jq.col(local) = tipCoordinateDerivative(x, bases, rod,
						static_cast<int>(static_cast<Eigen::Index>(rod) * r + local), -1);
			const Eigen::VectorXd fq = jq.transpose() * stiffness * error;
			result.force.segment(static_cast<Eigen::Index>(rod) * r, r).noalias() += fq;

			MatXd jb;
			if (result.hasBaseTerms) {
				jb = MatXd::Zero(6, 6);
				for (int local = 0; local < 6; ++local)
					jb.col(local) = tipCoordinateDerivative(x, bases, rod, -1,
							static_cast<int>(6 * rod + local));
				result.baseForce.segment(static_cast<Eigen::Index>(6 * rod), 6).noalias() +=
						jb.transpose() * stiffness * error;
			}
			if (!needTangent)
				continue;
			const MatXd kqq = jq.transpose() * stiffness * jq;
			if (result.tangentBlocks && rod < result.tangentBlocks->self.size())
				result.tangentBlocks->self[rod].noalias() += kqq;
			else if (result.tangent.rows() == static_cast<Eigen::Index>(qSize()))
				result.tangent.block(static_cast<Eigen::Index>(rod) * r,
						static_cast<Eigen::Index>(rod) * r, r, r).noalias() += kqq;
			if (result.hasBaseTerms && needBaseTangent
					&& result.qBaseTangent.size() != 0 && result.baseQTangent.size() != 0
					&& result.baseTangent.size() != 0) {
				const MatXd kqb = jq.transpose() * stiffness * jb;
				const Eigen::Index q0 = static_cast<Eigen::Index>(rod) * r;
				const Eigen::Index b0 = static_cast<Eigen::Index>(6 * rod);
				result.qBaseTangent.block(q0, b0, r, 6).noalias() += kqb;
				result.baseQTangent.block(b0, q0, 6, r).noalias() += kqb.transpose();
				result.baseTangent.block(b0, b0, 6, 6).noalias() += jb.transpose() * stiffness * jb;
			}
		}
	}

	AssemblyResult makeEmptyAssembly(const bool needTangent,
									 const bool useTangentBlocks = false,
									 const bool needBaseTerms = false,
									 const bool needBaseTangent = false) const
	{
		AssemblyResult result;
		const Eigen::Index n = static_cast<Eigen::Index>(qSize());
		result.force = Eigen::VectorXd::Zero(n);
		result.hasBaseTerms = needBaseTerms;
		if (needBaseTerms) {
			const Eigen::Index b = static_cast<Eigen::Index>(baseDofCount());
			result.baseForce = Eigen::VectorXd::Zero(b);
			if (needTangent && needBaseTangent) {
				result.qBaseTangent = MatXd::Zero(n, b);
				result.baseQTangent = MatXd::Zero(b, n);
				result.baseTangent = MatXd::Zero(b, b);
			}
		}
		const std::size_t cellCount = static_cast<std::size_t>(stripCount()) * nSections;
		result.cellEnergyDensity.assign(cellCount, 0.0);
		result.cellStrainNorm.assign(cellCount, 0.0);
		result.cellMeasure.assign(cellCount, 0.0);
		if (needTangent && useTangentBlocks)
			result.tangentBlocks = std::make_shared<TangentBlocks>(makeEmptyTangentBlocks());
		else if (needTangent)
			result.tangent = MatXd::Zero(n, n);
		return result;
	}

		bool shouldUseParallelAssembly(const bool needTangent) const
		{
			SOFA_UNUSED(needTangent);
			return parallelAssembly
				&& gaussPoints.size() >= static_cast<std::size_t>(parallelAssemblyMinGaussPoints)
				&& assemblyThreadCount() > 1;
		}

		unsigned int assemblyThreadCount() const
		{
			const unsigned int hardware = std::max(1u, std::thread::hardware_concurrency());
			const unsigned int autoThreads = hardware;
			const unsigned int requested = parallelAssemblyThreads == 0
										   ? autoThreads
										   : parallelAssemblyThreads;
			return std::max(1u, std::min<unsigned int>(requested, static_cast<unsigned int>(gaussPoints.size())));
		}

	void addGaussContribution(AssemblyResult &result,
							  const SectionStrains &q,
							  const StartPoses &starts,
							  const ExactPointCache &exactPointSteps,
							  const std::vector<StripAssemblyContext> &stripContexts,
							  const bool needTangent,
								  const bool needBaseTerms,
								  const bool needBaseTangent,
								  const std::vector<Transform> &bases,
								  const std::size_t gpIndex) const
		{
			const auto &gp = gaussPoints[gpIndex];
		const ShellState state = shellStrain(exactPointSteps, gp);
		const Vec12d xiRef = gpIndex < referenceXi.size() ? referenceXi[gpIndex] : Vec12d::Zero();
		const Vec12d delta = state.Xi - xiRef;
		const Mat12d &Hg = materialMatrixForStrip(gp.strip);
		const Vec12d S = Hg * delta;
		const double energyDensity = 0.5 * delta.dot(S);
		result.energy += gp.weight * energyDensity;
		const std::size_t cellIndex = static_cast<std::size_t>(gp.strip) * nSections + gp.section;
		if (cellIndex < result.cellEnergyDensity.size()) {
			result.cellEnergyDensity[cellIndex] += gp.weight * energyDensity;
			result.cellStrainNorm[cellIndex] += gp.weight * delta.norm();
			result.cellMeasure[cellIndex] += gp.weight;
		}

		const auto &context = stripContexts[gp.strip];
		if (needTangent) {
			Cache cache = buildCacheSecond(q, starts, exactPointSteps, gp, state, context, S);
			cache.materialH = Hg;
			addForceAndTangent(result, gp.weight, context, cache);
				if (needBaseTerms && needBaseTangent)
					addBaseForceAndTangent(result, gp.weight, context, cache, state, bases, Hg);
				else if (needBaseTerms)
					addBaseForceOnly(result, gp.weight, context, state, bases, S);
		} else {
			Cache cache = buildCacheSecond(q, starts, exactPointSteps, gp, state, context, S);
			cache.materialH = Hg;
			addForceOnly(result, gp.weight, context.active, cache);
			if (needBaseTerms)
				addBaseForceOnly(result, gp.weight, context, state, bases, S);
		}
	}

	void addGaussRange(AssemblyResult &result,
					   const SectionStrains &q,
					   const StartPoses &starts,
					   const ExactPointCache &exactPointSteps,
					   const std::vector<StripAssemblyContext> &stripContexts,
					   const bool needTangent,
					   const bool needBaseTerms,
					   const bool needBaseTangent,
					   const std::vector<Transform> &bases,
					   const std::size_t begin,
					   const std::size_t end) const
	{
		for (std::size_t gpIndex = begin; gpIndex < end; ++gpIndex)
			addGaussContribution(result, q, starts, exactPointSteps, stripContexts,
								 needTangent, needBaseTerms, needBaseTangent, bases, gpIndex);
	}

		AssemblyResult assembleParallel(const SectionStrains &q,
										const StartPoses &starts,
										const ExactPointCache &exactPointSteps,
										const std::vector<StripAssemblyContext> &stripContexts,
										const bool needTangent,
										const bool useTangentBlocks,
										const bool needBaseTerms,
										const bool needBaseTangent,
										const std::vector<Transform> &bases) const
		{
			const unsigned int threadCount = assemblyThreadCount();
			const std::size_t n = gaussPoints.size();
			const std::size_t chunkSize = (n + threadCount - 1) / threadCount;
			std::vector<std::future<AssemblyResult>> futures;
			futures.reserve(threadCount);

			for (std::size_t begin = 0; begin < n; begin += chunkSize) {
				const std::size_t end = std::min(n, begin + chunkSize);
				futures.emplace_back(std::async(std::launch::async,
					[this, &q, &starts, &exactPointSteps, &stripContexts,
					 &bases, needTangent, useTangentBlocks, needBaseTerms,
					 needBaseTangent, begin, end]() {
						AssemblyResult local = makeEmptyAssembly(needTangent, useTangentBlocks, needBaseTerms, needBaseTangent);
						addGaussRange(local, q, starts, exactPointSteps, stripContexts,
										  needTangent, needBaseTerms, needBaseTangent, bases, begin, end);
						return local;
					}));
			}

			AssemblyResult result = makeEmptyAssembly(needTangent, useTangentBlocks, needBaseTerms, needBaseTangent);
			for (auto &future : futures) {
				AssemblyResult local = future.get();
				result.force.noalias() += local.force;
				if (result.hasBaseTerms && local.hasBaseTerms) {
					result.baseForce.noalias() += local.baseForce;
					if (needTangent && needBaseTangent) {
						result.qBaseTangent.noalias() += local.qBaseTangent;
						result.baseQTangent.noalias() += local.baseQTangent;
						result.baseTangent.noalias() += local.baseTangent;
					}
				}
				if (needTangent && result.tangentBlocks && local.tangentBlocks)
					mergeTangentBlocks(*result.tangentBlocks, *local.tangentBlocks);
				else if (needTangent)
					result.tangent.noalias() += local.tangent;
				result.energy += local.energy;
				for (std::size_t i = 0; i < result.cellEnergyDensity.size()
					 && i < local.cellEnergyDensity.size()
					 && i < result.cellStrainNorm.size()
					 && i < local.cellStrainNorm.size()
					 && i < result.cellMeasure.size()
					 && i < local.cellMeasure.size(); ++i) {
					result.cellEnergyDensity[i] += local.cellEnergyDensity[i];
					result.cellStrainNorm[i] += local.cellStrainNorm[i];
					result.cellMeasure[i] += local.cellMeasure[i];
				}
			}
			return result;
		}

	void buildGaussPoints()
	{
		gaussPoints.clear();
		constexpr double a = 0.57735026918962576451;
		const std::array<double, 2> abscissae{-a, a};
		for (unsigned int strip = 0; strip < stripCount(); ++strip) {
			const auto [left, right] = stripPair(strip);
			const double h = stripWidth(strip);
			for (unsigned int sec = 0; sec < nSections; ++sec) {
				const double Lk = 0.5 * (sectionLength(left, sec) + sectionLength(right, sec));
				for (std::size_t shIndex = 0; shIndex < abscissae.size(); ++shIndex) {
					const double sh = abscissae[shIndex];
					for (const double th : abscissae) {
						const double alpha = 0.5 * (1.0 + sh);
						const double s = alpha * Lk;
						const double y = 0.5 * h * (1.0 + th);
						GaussPoint gp;
						gp.strip = strip;
						gp.section = sec;
						gp.axialPoint = 2u * sec + static_cast<unsigned int>(shIndex);
						gp.x = (static_cast<double>(sec) + alpha) / static_cast<double>(nSections);
						gp.s = s;
						gp.alpha = alpha;
						gp.y = y;
						gp.h = h;
						gp.lambda = y / h;
						gp.weight = Lk * h / 4.0;
						gaussPoints.push_back(gp);
					}
				}
			}
		}
	}

	double stripWidth(const unsigned int strip) const
	{
		const auto [left, right] = stripPair(strip);
		return (rodBases[right].r - rodBases[left].r).norm();
	}

	std::pair<unsigned int, unsigned int> stripPair(const unsigned int strip) const
	{
		const unsigned int left = strip;
		const unsigned int right = closed ? ((strip + 1) % nRods) : (strip + 1);
		return {left, right};
	}

	ShellState shellStateFromRods(const GaussPoint &gp,
								 const RodState &left,
								 const RodState &right) const
	{
		ShellState state;
		state.strip = gp.strip;
		const StripTopologyContext &topo = stripTopologyCache[gp.strip];
		state.leftRod = topo.leftRod;
		state.rightRod = topo.rightRod;
		state.left = left;
		state.right = right;
		state.section = gp.section;
		state.s = gp.s;
		state.h = gp.h;
		state.lambda = gp.lambda;

		const Mat3d R0 = state.left.g.R;
		const Mat3d R1 = state.right.g.R;
		const Vec3d r0 = state.left.g.r;
		const Vec3d r1 = state.right.g.r;
		const Vec6d xi0 = state.left.xi;
		const Vec6d xi1 = state.right.xi;
		const Vec3d k0 = xi0.template segment<3>(0);
		const Vec3d G0 = xi0.template segment<3>(3);
		const Vec3d k1 = xi1.template segment<3>(0);
		const Vec3d G1 = xi1.template segment<3>(3);

		const Mat3d A = R0.transpose() * R1;
		const Vec3d theta = so3Log(A);
		const Mat3d Srot = so3Exp(state.lambda * theta);
		state.g.R = R0 * Srot;
		state.g.r = (1.0 - state.lambda) * r0 + state.lambda * r1;

		const Vec3d thetaS = so3RightJacobianInv(theta) * (k1 - A.transpose() * k0);
		const Vec3d kappa1 = Srot.transpose() * k0
							+ so3RightJacobian(state.lambda * theta) * (state.lambda * thetaS);
		const Vec3d Gamma1 = state.g.R.transpose()
							* ((1.0 - state.lambda) * (R0 * G0) + state.lambda * (R1 * G1));
		const Vec3d kappa2 = theta / state.h;
		const Vec3d Gamma2 = state.g.R.transpose() * (r1 - r0) / state.h;

		state.xi1 << kappa1, Gamma1;
		state.xi2 << kappa2, Gamma2;
		state.Xi << state.xi1, state.xi2;
		return state;
	}

	ShellState shellStrain(const ExactPointCache &exactPointSteps,
						   const GaussPoint &gp) const
	{
		const StripTopologyContext &topo = stripTopologyCache[gp.strip];
		return shellStateFromRods(gp,
			exactPointSteps[topo.leftRod][gp.axialPoint].state,
			exactPointSteps[topo.rightRod][gp.axialPoint].state);
	}

	ShellState shellStrainAt(const SectionStrains &q,
							 const StartPoses &starts,
							 const unsigned int strip,
							 const double u,
							 const double lambda) const
	{
		GaussPoint gp;
		gp.strip = strip;
		const double scaled = std::clamp(u, 0.0, 1.0) * static_cast<double>(nSections);
		const unsigned int section = std::min<unsigned int>(nSections - 1, static_cast<unsigned int>(scaled));
		const double alpha = std::min(1.0, std::max(0.0, scaled - static_cast<double>(section)));
		gp.section = section;
		gp.x = u;
		gp.alpha = alpha;
		gp.s = alpha * 0.5 * (sectionLength(stripTopologyCache[strip].leftRod, section)
							   + sectionLength(stripTopologyCache[strip].rightRod, section));
		gp.h = stripWidth(strip);
		gp.lambda = lambda;

		const StripTopologyContext &topo = stripTopologyCache[strip];
		return shellStateFromRods(
			gp,
			rodStateAtSectionS(q, starts, topo.leftRod, section,
				alpha * sectionLength(topo.leftRod, section)),
			rodStateAtSectionS(q, starts, topo.rightRod, section,
				alpha * sectionLength(topo.rightRod, section)));
	}
